# **************************************************************************
# *
# * Authors:     Roberto Marabini (roberto@cnb.csic.es)
# *              Yunior C. Fonseca Reyna (cfonseca@cnb.csic.es)
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import os
import tempfile

from pathlib import Path

import pwem
import pyworkflow.utils as pwutils
from glob import glob

from pyworkflow import SPA, TOMO, MODELLING

from .constants import (CHIMERA_HOME, ALPHAFOLD_HOME, ALPHAFOLD_DATABASE_DIR,
                        chimeraTARs, V1_11_1, V1_12, CHIMERA_FLATPAK_ID)
from .flatpak import is_installed, ask_install_scope, given_install_scope, license_accepted_beforehand
from .distro_package import package_for
from pyworkflow.utils import redStr

__version__ = "4.0.1"
_logo = "chimerax_logo.png"
_references = ['Goddard2018']


class Plugin(pwem.Plugin):
    _homeVar = CHIMERA_HOME
    _pathVars = [CHIMERA_HOME]
    _supportedVersions = chimeraTARs.keys()
    _currentVersion = V1_12
    _fullVersion = 'chimerax-%s' % _currentVersion
    _processingField = [SPA, TOMO, MODELLING]
    answer = None

    def __init__(self):
        super().__init__()
        # Change package name to be chimerax
        # Ideally we could have changed the folder from chimera to chimerax --> chimera module is highly used by
        # other plugins and would require updating all of them.
        self._name = "chimerax"

    @classmethod
    def _defineVariables(cls):
        cls._defineEmVar(CHIMERA_HOME, cls._fullVersion)
        cls._defineVar(ALPHAFOLD_HOME, None)
        cls._defineVar(ALPHAFOLD_DATABASE_DIR, None)

    @classmethod
    def getEnviron(cls):
        environ = pwutils.Environ(os.environ)
        d = {}
        # d['PATH'] = cls.getHome('bin')
        d['PATH'] = cls.getHome('bin')
        if "REMOTE_MESA_LIB" in os.environ:
            d["LD_LIBRARY_PATH"] = os.environ['REMOTE_MESA_LIB']
        environ.update(d, position=pwutils.Environ.BEGIN)
        return environ

    @classmethod
    def runChimeraProgram(cls, program, args="", cwd=None, extraEnv=None):
        """ Internal shortcut function to launch chimera program. """
        env = cls.getEnviron()

        if extraEnv:
            env.update(extraEnv)

        pwutils.runJob(None, program, args, env=env, cwd=cwd)

    @classmethod
    def getProgram(cls, progName="ChimeraX"):
        """ Return the program binary that will be used. """
        # return f"flatpak run {CHIMERA_FLATPAK_ID}"
        cmd = cls.getHome('bin', progName)
        return str(cmd)

    @classmethod
    def getPython(cls, progName="python*"):
        return cls.getProgram()
        # """ Return the program binary that will be used. """
        # path = glob(cls.getHome('bin', progName))
        # # todo only run this "vglrun in test mode
        # # return "vglrun " +  path[0]
        # return path[0]

    @classmethod
    def defineBinaries(cls, env):
        # env.showOnly = True
        from scipion.install.funcs import VOID_TGZ

        # cls.defineChimeraXInstallation(env, V1_1, default=True)
        cls.defineChimeraXInstallation(env,
                                       cls._currentVersion,
                                       default=True,
                                       tarDir=chimeraTARs[cls._currentVersion])
        print("ChimeraX installation defined.")
        # Scipion plugin for chimera.
        # It will depend on the version currently active
        pathToPlugin = os.path.join(os.path.dirname(__file__),
                                    "Bundles", "scipion")
        pathToBinary = cls.getProgram()
        print("Path to ChimeraX binary: %s" % pathToBinary)
        activeVersion = cls.getActiveVersion()
        installationFlagFile = "installed-%s" % activeVersion
        # flatpack can not access the /tmp directory, 
        # so we create the temporary file in the home directory.
        with tempfile.NamedTemporaryFile(dir=Path.home(),
                                         mode="w",
                                         delete=False,
                                         suffix=".cxc") as tmpFile:
            tmpFile.write("toolshed install QScore\n")
            tmpFile.write(f"devel install {pathToPlugin}\n")
            tmpFn = tmpFile.name

        installPluginsCommand = [(f"{pathToBinary} --nogui --exit {tmpFn} && "
                                  f"touch {installationFlagFile}",
                                  installationFlagFile)]
        import inspect

        env.addPackage('chimera', version=__version__,
                       tar=VOID_TGZ,
                       default=True,
                       # needsProgs=["flatpak"],  # error message is not clear when flatpak is not installed, 
                       # so we check it in the installation function and exit with a clear message.
                       commands=installPluginsCommand)

    @classmethod
    def defineChimeraXInstallation(cls,
                                   env,
                                   version,
                                   default=False,
                                   tarDir=None):

        import shutil
        import sys

        unattended = given_install_scope() is not None
        launcher = (f"mkdir -p chimerax-{version}/bin &&\
                 echo 'flatpak run {CHIMERA_FLATPAK_ID} $*'> chimerax-{version}/bin/ChimeraX &&\
                 chmod +x chimerax-{version}/bin/ChimeraX")
        extractionDir = os.path.join("bin", "ChimeraX")
        if tarDir:
            extractionDir = os.path.join("..", tarDir, extractionDir)

        if shutil.which("flatpak") is not None and is_installed(CHIMERA_FLATPAK_ID):
            # Installed already, for this user or the whole system (e.g. by an administrator): nothing is
            # downloaded nor asked, but Scipion still needs its launcher, chimerax-<version>/bin/ChimeraX
            print(f"{CHIMERA_FLATPAK_ID} already installed: only its launcher for Scipion is made.")
            from scipion.install.funcs import VOID_TGZ
            env.addPackage('chimerax', version=version, tar=VOID_TGZ, default=default,
                           commands=[(f"cd .. && {launcher}", extractionDir)])
            return

        package = package_for(version)
        if package:
            # UCSF makes a package (.deb or .rpm) for this distribution: unpacked in Scipion's software folder, it
            # needs no sudo, no flatpak and no Flathub runtime
            cls.defineChimeraXFromPackage(env, version, package["file"], extractionDir, default)
            return

        # No package for this distribution (e.g. Ubuntu 20.04): ChimeraX's flatpak
        if shutil.which("flatpak") is None:
            print(redStr("Flatpak is not installed"))
            print(redStr("Please install Flatpak (sudo apt install flatpak) "
                         "and try again."))
            if not unattended:
                sys.exit(1)
            # Installing without a terminal: the installation fails with the message, instead of the whole program
            from scipion.install.funcs import VOID_TGZ
            env.addPackage('chimerax', version=version, tar=VOID_TGZ, default=default,
                           commands=[('echo "Flatpak is not installed: sudo apt install flatpak" >&2 && false',
                                      "chimerax-%s/bin/ChimeraX" % version)])
            return

        if cls.answer is None:
            cls.answer = given_install_scope() or ask_install_scope()
        if cls.answer == "user":
            print("Installing ChimeraX for the current user.")
            # ChimeraX needs a Flathub runtime (org.freedesktop.Platform): a user without Flathub configured gets it
            # for themselves (no sudo needed). Installing a bundle, older flatpaks (1.12, Ubuntu 22.04) do not look
            # for its runtime in Flathub: the runtime the bundle names ("runtime=..." in its metadata) is installed
            # first, unless it already is (for the user or the whole system)
            flags = "-y --noninteractive " if unattended else ""
            bundle = f"ChimeraX-{version}.flatpak"
            flathub = ("flatpak remote-add --user --if-not-exists flathub "
                       "https://dl.flathub.org/repo/flathub.flatpakrepo && ")
            runtime = (f"RT=$(grep -a -m1 -o '^runtime=[^[:space:]]*' {bundle} | cut -d= -f2) && "
                       f"{{ [ -z \"$RT\" ] || flatpak info \"${{RT%%/*}}//${{RT##*/}}\" > /dev/null 2>&1 || "
                       f"flatpak install --user {flags}flathub \"${{RT%%/*}}//${{RT##*/}}\"; }} && ")
            flatpak_cmd = f"{flathub}{runtime}flatpak install --user {flags}{bundle}"
        elif cls.answer == "system":
            # Without a terminal sudo cannot ask for a password: it fails at once instead (-n)
            flatpak_cmd = f"sudo {'-n ' if unattended else ''}flatpak install -y ChimeraX-{version}.flatpak"
        else:
            print("Installation cancelled.")
            sys.exit(0)

        from scipion.install.funcs import \
            VOID_TGZ  # Local import to avoid having scipion-app installed when building the package.

        getchimera_script = os.path.join(
            os.path.dirname(__file__), "getchimera.py")

        chimera_cmds = [
            ("""cd .. &&\
                python %s %s""" % (getchimera_script, version),
                "../ChimeraX-%s.flatpak" % version),
            # Once installed in flatpak, the downloaded bundle (~440 MB) is not needed any more
            (f"""cd .. &&\
                 {flatpak_cmd} &&\
                 {launcher} &&\
                 rm -f ChimeraX-{version}.flatpak""", extractionDir)]
        # tk_html_widgets only shows the license window: not needed when the license was accepted beforehand
        if not license_accepted_beforehand():
            chimera_cmds.insert(0, ("pip install https://github.com/scipion-em/tk_html_widgets/archive/master.zip", []))
        print("ChimeraX installation commands: %s" % chimera_cmds)
        env.addPackage('chimerax', version=version,
                       tar=VOID_TGZ,
                       default=default,
                       commands=chimera_cmds,
                       )

    @classmethod
    def defineChimeraXFromPackage(cls, env, version, file, extractionDir, default=False):
        """ ChimeraX from UCSF's package for this distribution: downloaded (its license accepted as for the
        flatpak), unpacked in chimerax-<version> with the system libraries it lacks, and run by the launcher
        chimerax-<version>/bin/ChimeraX. """
        from scipion.install.funcs import VOID_TGZ

        here = os.path.dirname(__file__)
        package = os.path.basename(file)
        print("Installing ChimeraX %s from the package of this distribution: %s" % (version, package))
        commands = [
            (f"cd .. && python {os.path.join(here, 'getchimera.py')} {version} {file}", f"../{package}"),
            # The downloaded package (~450 MB) goes once unpacked
            (f"cd .. && python {os.path.join(here, 'distro_package.py')} install {version} {package} "
             f"chimerax-{version}", extractionDir)]
        # tk_html_widgets only shows the license window: not needed when the license was accepted beforehand
        if not license_accepted_beforehand():
            commands.insert(0, ("pip install https://github.com/scipion-em/tk_html_widgets/archive/master.zip", []))
        env.addPackage('chimerax', version=version, tar=VOID_TGZ, default=default, commands=commands)
