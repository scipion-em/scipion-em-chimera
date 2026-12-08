# **************************************************************************
# * ChimeraX from the package UCSF makes for the Linux distribution, unpacked without sudo; flatpak only when there
# * is no package for it
# **************************************************************************
import os
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

from chimera import distro_package as dp

UBUNTU_24 = {"ID": "ubuntu", "VERSION_ID": "24.04", "UBUNTU_CODENAME": "noble"}
ALL_TOOLS = lambda name: "/usr/bin/" + name


class TestPackageChoice(unittest.TestCase):

    def test_ubuntuGetsItsDeb(self):
        self.assertEqual(dp.package_for("1.12", UBUNTU_24, "x86_64", ALL_TOOLS),
                         {"kind": "deb", "file": "1.12/ubuntu-24.04/ucsf-chimerax_1.12ubuntu24.04_amd64.deb"})
        jammy = dp.package_for("1.12", {"ID": "ubuntu", "VERSION_ID": "22.04"}, "x86_64", ALL_TOOLS)
        self.assertEqual(jammy["file"], "1.12/ubuntu-22.04/ucsf-chimerax_1.12ubuntu22.04_amd64.deb")

    def test_derivativesGoByTheirUbuntuOrDebian(self):
        mint = {"ID": "linuxmint", "ID_LIKE": "ubuntu debian", "VERSION_ID": "22", "UBUNTU_CODENAME": "noble"}
        self.assertIn("ubuntu-24.04", dp.package_for("1.12", mint, "x86_64", ALL_TOOLS)["file"])
        debian = {"ID": "debian", "VERSION_ID": "12"}
        self.assertIn("ubuntu-22.04", dp.package_for("1.12", debian, "x86_64", ALL_TOOLS)["file"])

    def test_redHatFamilyGetsItsRpm(self):
        rocky = {"ID": "rocky", "ID_LIKE": "rhel centos fedora", "VERSION_ID": "9.4"}
        self.assertEqual(dp.package_for("1.12", rocky, "x86_64", ALL_TOOLS),
                         {"kind": "rpm", "file": "1.12/centos-9/ucsf-chimerax-1.12-1.el9.x86_64.rpm"})

    def test_noPackageMeansFlatpak(self):
        self.assertIsNone(dp.package_for("1.12", {"ID": "ubuntu", "VERSION_ID": "20.04"}, "x86_64", ALL_TOOLS))
        self.assertIsNone(dp.package_for("1.12", {"ID": "fedora", "VERSION_ID": "40"}, "x86_64", ALL_TOOLS))
        self.assertIsNone(dp.package_for("1.12", UBUNTU_24, "aarch64", ALL_TOOLS))
        # Without the tool to unpack it
        self.assertIsNone(dp.package_for("1.12", UBUNTU_24, "x86_64", lambda name: None))
        self.assertIsNone(dp.package_for("1.12", {}, "x86_64", ALL_TOOLS))

    def test_readsOsRelease(self):
        with tempfile.NamedTemporaryFile("w", suffix="os-release", delete=False) as handle:
            handle.write('NAME="Ubuntu"\nID=ubuntu\nVERSION_ID="24.04"\n# comment\n')
        try:
            self.assertEqual(dp.os_release(handle.name), {"NAME": "Ubuntu", "ID": "ubuntu", "VERSION_ID": "24.04"})
        finally:
            os.remove(handle.name)
        self.assertEqual(dp.os_release("/nowhere/os-release"), {})


class TestSystemLibraries(unittest.TestCase):

    def test_parsesDepends(self):
        self.assertEqual(dp.parse_depends("libc6 (>= 2.39), libgl1 | libgl1-mesa-glx, ffmpeg, libfoo:amd64"),
                         [["libc6"], ["libgl1", "libgl1-mesa-glx"], ["ffmpeg"], ["libfoo"]])

    def test_onlyMissingLibrariesAreFetched(self):
        installed = {"libc6", "libgl1-mesa-glx", "libxcb-image0"}.__contains__
        depends = {"cx.deb": [["libc6"], ["libgl1", "libgl1-mesa-glx"], ["libxcb-cursor0"], ["ffmpeg"]],
                   "libxcb-cursor0.deb": [["libxcb-image0"], ["libxcb-render-util0"]],
                   "libxcb-render-util0.deb": [["libc6"]]}
        downloaded = []

        def run(command, cwd=None, **kwargs):
            if command[:2] == ["apt-get", "download"]:
                downloaded.append(command[2])
                open(os.path.join(cwd, command[2] + ".deb"), "w").close()
            return mock.Mock(returncode=0, stdout="")

        folder = tempfile.mkdtemp()
        try:
            got, failed, optional = dp.fetch_libraries(
                "cx.deb", folder, installed, lambda deb: depends.get(os.path.basename(deb), []), run)
        finally:
            shutil.rmtree(folder)
        # What the fetched library needs in turn comes too; programs are only told
        self.assertEqual(got, ["libxcb-cursor0", "libxcb-render-util0"])
        self.assertEqual(downloaded, got)
        self.assertEqual(failed, [])
        self.assertEqual(optional, ["ffmpeg"])

    def test_aLibraryThatCannotBeFetchedIsTold(self):
        folder = tempfile.mkdtemp()
        try:
            got, failed, _ = dp.fetch_libraries("cx.deb", folder, lambda name: False,
                                                lambda deb: [["libgone"]],
                                                lambda command, **kwargs: mock.Mock(returncode=100))
        finally:
            shutil.rmtree(folder)
        self.assertEqual((got, failed), ([], ["libgone"]))


@unittest.skipUnless(shutil.which("dpkg-deb"), "dpkg-deb is needed to build a package")
class TestInstallFromAPackage(unittest.TestCase):

    def test_unpacksWritesTheLauncherAndRemovesThePackage(self):
        work = tempfile.mkdtemp()
        try:
            # A tiny package laid out as UCSF's: /usr/lib/ucsf-chimerax/bin/ChimeraX and the /usr/bin link to it
            build = os.path.join(work, "build")
            program = os.path.join(build, "usr", "lib", "ucsf-chimerax", "bin", "ChimeraX")
            os.makedirs(os.path.dirname(program))
            with open(program, "w") as handle:
                handle.write('#!/bin/sh\necho "fake ChimeraX $*"\n')
            os.chmod(program, 0o755)
            os.makedirs(os.path.join(build, "usr", "bin"))
            os.symlink("../../usr/lib/ucsf-chimerax/bin/ChimeraX", os.path.join(build, "usr", "bin", "chimerax"))
            os.makedirs(os.path.join(build, "DEBIAN"))
            with open(os.path.join(build, "DEBIAN", "control"), "w") as handle:
                handle.write("Package: ucsf-chimerax\nVersion: 1.12\nArchitecture: amd64\nMaintainer: test\n"
                             "Description: test\nDepends: libc6\n")
            package = os.path.join(work, "cx.deb")
            subprocess.run(["dpkg-deb", "--build", build, package], check=True, stdout=subprocess.DEVNULL)

            folder = os.path.join(work, "chimerax-1.12")
            with mock.patch.object(dp, "fetch_libraries", return_value=([], [], [])):
                dp.install("1.12", package, folder)

            launcher = os.path.join(folder, "bin", "ChimeraX")
            self.assertFalse(os.path.exists(package))
            output = subprocess.run([launcher, "--nogui", "x y"], stdout=subprocess.PIPE,
                                    universal_newlines=True, check=True).stdout
            self.assertEqual(output.strip(), "fake ChimeraX --nogui x y")
            self.assertIn("cx/usr/lib/ucsf-chimerax/bin/ChimeraX", open(launcher).read())
        finally:
            shutil.rmtree(work)


class TestPluginChoosesThePackage(unittest.TestCase):

    def test_packageInsteadOfFlatpak(self):
        from chimera import Plugin
        from chimera import flatpak

        class Env:
            def __init__(self):
                self.packages = []

            def addPackage(self, name, **kwargs):
                self.packages.append((name, kwargs))

        env = Env()
        package = {"kind": "deb", "file": "1.12/ubuntu-24.04/ucsf-chimerax_1.12ubuntu24.04_amd64.deb"}
        with mock.patch.dict(os.environ, {flatpak.SCOPE_VARIABLE: "user", flatpak.LICENSE_VARIABLE: "1"}), \
                mock.patch("shutil.which", return_value=None), \
                mock.patch("chimera.package_for", return_value=package), \
                mock.patch("chimera.ask_install_scope", side_effect=AssertionError("nothing is asked")):
            Plugin.defineChimeraXInstallation(env, "1.12", default=True, tarDir="chimerax-1.12")
        commands = env.packages[0][1]["commands"]
        self.assertEqual(len(commands), 2)
        download, unpack = commands
        self.assertIn("getchimera.py 1.12 1.12/ubuntu-24.04/ucsf-chimerax_1.12ubuntu24.04_amd64.deb", download[0])
        self.assertEqual(download[1], "../ucsf-chimerax_1.12ubuntu24.04_amd64.deb")
        self.assertIn("distro_package.py install 1.12 ucsf-chimerax_1.12ubuntu24.04_amd64.deb chimerax-1.12",
                      unpack[0])
        self.assertEqual(unpack[1], os.path.join("..", "chimerax-1.12", "bin", "ChimeraX"))
        self.assertFalse(any("flatpak" in command for command, _ in commands))

    def test_aFlatpakInstalledAlreadyIsKept(self):
        from chimera import Plugin
        env = mock.Mock()
        with mock.patch("shutil.which", return_value="/usr/bin/flatpak"), \
                mock.patch("chimera.is_installed", return_value=True), \
                mock.patch("chimera.package_for", side_effect=AssertionError("not looked for")):
            Plugin.defineChimeraXInstallation(env, "1.12", default=True)
        command = env.addPackage.call_args[1]["commands"][0][0]
        self.assertIn("flatpak run", command)
