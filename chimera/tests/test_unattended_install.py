# **************************************************************************
# * Installing ChimeraX without anyone at a terminal (e.g. from a web page): the answers are given beforehand in
# * CHIMERA_INSTALL_SCOPE and CHIMERA_LICENSE_ACCEPTED, and nothing is asked. Without them, it asks as always.
# **************************************************************************
import os
import sys
import unittest
from unittest import mock

from chimera import flatpak
from chimera import getchimera


class TestUnattendedInstall(unittest.TestCase):

    def test_scopeGivenBeforehand(self):
        with mock.patch.dict(os.environ, {flatpak.SCOPE_VARIABLE: "User"}):
            self.assertEqual(flatpak.given_install_scope(), "user")
        with mock.patch.dict(os.environ, {flatpak.SCOPE_VARIABLE: "anything"}):
            self.assertIsNone(flatpak.given_install_scope())
        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertIsNone(flatpak.given_install_scope())
            self.assertFalse(flatpak.license_accepted_beforehand())

    def test_acceptedLicenseDownloadsWithoutWindow(self):
        """ No window is opened (tkinter is never imported): the license is accepted on UCSF's page. """
        with mock.patch.dict(os.environ, {getchimera.LICENSE_VARIABLE: "1"}), \
                mock.patch.object(getchimera.os.path, "exists", return_value=False), \
                mock.patch.object(getchimera, "downloadAccepted", return_value=0) as download, \
                mock.patch.dict(sys.modules, {"tkinter": None}):
            with self.assertRaises(SystemExit) as finished:
                getchimera.getChimeraX("1.12")
        download.assert_called_once_with("1.12", None)
        self.assertIn(finished.exception.code, (None, 0))

    def test_failedDownloadFails(self):
        with mock.patch.dict(os.environ, {getchimera.LICENSE_VARIABLE: "1"}), \
                mock.patch.object(getchimera.os.path, "exists", return_value=False), \
                mock.patch.object(getchimera, "downloadAccepted", return_value=256):
            with self.assertRaises(SystemExit) as finished:
                getchimera.getChimeraX("1.12")
        self.assertEqual(finished.exception.code, 1)

    def test_withoutFlatpakUnattendedFailsOnlyTheInstallation(self):
        """ Defining the binaries never exits the program: the installation command fails with the message. """
        from chimera import Plugin

        class Env:
            def __init__(self):
                self.packages = []

            def addPackage(self, name, **kwargs):
                self.packages.append((name, kwargs))

        env = Env()
        with mock.patch.dict(os.environ, {flatpak.SCOPE_VARIABLE: "user"}), \
                mock.patch("shutil.which", return_value=None), mock.patch("chimera.package_for", return_value=None):
            Plugin.defineChimeraXInstallation(env, "1.12", default=True)
        self.assertEqual([name for name, _ in env.packages], ["chimerax"])
        command = env.packages[0][1]["commands"][0][0]
        self.assertIn("Flatpak is not installed", command)
        self.assertTrue(command.endswith("false"))

    def test_withoutFlatpakAtATerminalStillExits(self):
        with mock.patch.dict(os.environ, {}, clear=False), mock.patch("shutil.which", return_value=None), \
                mock.patch("chimera.package_for", return_value=None):
            os.environ.pop(flatpak.SCOPE_VARIABLE, None)
            from chimera import Plugin
            with self.assertRaises(SystemExit):
                Plugin.defineChimeraXInstallation(mock.Mock(), "1.12", default=True)

    def test_acceptedLicenseNeedsNoLicenseWindowPackage(self):
        """ tk_html_widgets only shows the license window: installed only when that window may open. """
        from chimera import Plugin

        class Env:
            def __init__(self):
                self.packages = []

            def addPackage(self, name, **kwargs):
                self.packages.append((name, kwargs))

        def commands(environ):
            env = Env()
            with mock.patch.dict(os.environ, environ), mock.patch("shutil.which", return_value="/usr/bin/flatpak"), \
                    mock.patch("chimera.is_installed", return_value=False), mock.patch.object(Plugin, "answer", None), \
                    mock.patch("chimera.package_for", return_value=None):
                Plugin.defineChimeraXInstallation(env, "1.12", default=True)
            return [command for command, _ in env.packages[0][1]["commands"]]

        unattended = commands({flatpak.SCOPE_VARIABLE: "user", flatpak.LICENSE_VARIABLE: "1"})
        self.assertFalse(any("tk_html_widgets" in command for command in unattended))
        self.assertTrue(any("--noninteractive" in command for command in unattended))
        # The runtime comes from Flathub, added for the user when missing
        self.assertTrue(any("remote-add --user --if-not-exists flathub" in command for command in unattended))
        # The runtime the bundle names is installed before the bundle, unless it already is
        install = next(command for command in unattended if "ChimeraX-1.12.flatpak &&" in command)
        self.assertLess(install.index("grep -a -m1 -o '^runtime="),
                        install.index("install --user -y --noninteractive ChimeraX-1.12.flatpak"))
        self.assertIn('flatpak info "${RT%%/*}//${RT##*/}"', install)
        self.assertIn('flatpak install --user -y --noninteractive flathub "${RT%%/*}//${RT##*/}"', install)
        # The downloaded bundle goes once installed (and only then: last, after the launcher)
        self.assertTrue(install.rstrip().endswith("rm -f ChimeraX-1.12.flatpak"))
        with mock.patch.dict(os.environ, {}, clear=False):
            os.environ.pop(flatpak.LICENSE_VARIABLE, None)
            atATerminal = commands({flatpak.SCOPE_VARIABLE: "user"})
        self.assertIn("tk_html_widgets", atATerminal[0])

    def test_installedAlreadyOnlyMakesTheLauncher(self):
        """ ChimeraX installed already (for the user or the whole system, e.g. by an administrator): nothing is
        downloaded nor asked, but Scipion's launcher chimerax-<version>/bin/ChimeraX is still made. """
        from chimera import Plugin

        class Env:
            def __init__(self):
                self.packages = []

            def addPackage(self, name, **kwargs):
                self.packages.append((name, kwargs))

        env = Env()
        with mock.patch("shutil.which", return_value="/usr/bin/flatpak"), \
                mock.patch("chimera.is_installed", return_value=True), \
                mock.patch("chimera.ask_install_scope", side_effect=AssertionError("nothing is asked")):
            Plugin.defineChimeraXInstallation(env, "1.12", default=True)
        self.assertEqual([name for name, _ in env.packages], ["chimerax"])
        commands = env.packages[0][1]["commands"]
        self.assertEqual(len(commands), 1)
        command, target = commands[0]
        self.assertIn("chimerax-1.12/bin/ChimeraX", command)
        self.assertNotIn("getchimera", command)
        self.assertNotIn("flatpak install", command)
        self.assertEqual(target, os.path.join("bin", "ChimeraX"))

    def test_installedLooksAtUserAndSystem(self):
        with mock.patch.object(flatpak.subprocess, "run", return_value=mock.Mock(returncode=0)) as run:
            self.assertTrue(flatpak.is_installed("edu.ucsf.rbvi.ChimeraX"))
        self.assertEqual(run.call_args[0][0], ["flatpak", "info", "edu.ucsf.rbvi.ChimeraX"])
        with mock.patch.object(flatpak.subprocess, "run", side_effect=FileNotFoundError):
            self.assertFalse(flatpak.is_installed("edu.ucsf.rbvi.ChimeraX"))
