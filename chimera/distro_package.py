""" ChimeraX from the package UCSF makes for the Linux distribution (.deb or .rpm), unpacked in Scipion's software
folder: no sudo, no flatpak and no Flathub runtime are needed. Flatpak is left for the distributions UCSF makes no
package for (e.g. Ubuntu 20.04).

Run on its own as the installation step (it cannot import Scipion):

    python distro_package.py install <version> <package file> <installation folder>

It unpacks the package in <installation folder>/cx, gets (without sudo) the system libraries the package needs and
the machine lacks (Debian and Ubuntu only) in <installation folder>/syslibs, writes the launcher Scipion runs,
<installation folder>/bin/ChimeraX, and removes the downloaded package.
"""
import os
import platform
import re
import shutil
import subprocess
import sys

# UCSF's folder for each distribution, and the name of its package (version, e.g. 1.12)
DEB_FILE = "{version}/{folder}/ucsf-chimerax_{version}{tag}_amd64.deb"
RPM_FILE = "{version}/{folder}/ucsf-chimerax-{version}-1.{tag}.x86_64.rpm"
# Ubuntu release -> UCSF's folder. Debian and Ubuntu based distributions (Mint, Pop!_OS...) go by the Ubuntu release
# they are made from; Debian 12 is what Ubuntu 22.04 builds on, Debian 13 what Ubuntu 24.04 does
UBUNTU = {"22.04": "ubuntu-22.04", "24.04": "ubuntu-24.04"}
UBUNTU_CODENAMES = {"jammy": "22.04", "noble": "24.04"}
DEBIAN = {"12": "22.04", "13": "24.04"}
# Red Hat major release -> UCSF's folder (Rocky, AlmaLinux, CentOS Stream... alike)
REDHAT = {"9": ("centos-9", "el9"), "10": ("centos-10", "el10")}
REDHAT_IDS = ("rhel", "centos", "rocky", "almalinux", "ol", "fedora")

LAUNCHER = """#!/bin/sh
# Scipion's launcher of ChimeraX, unpacked from the package of the distribution
HERE="$(cd "$(dirname "$0")/.." && pwd)"
if [ -d "$HERE/syslibs" ]; then
    export LD_LIBRARY_PATH="$HERE/syslibs/usr/lib/x86_64-linux-gnu:$HERE/syslibs/lib/x86_64-linux-gnu${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}"
fi
exec "$HERE/{binary}" "$@"
"""


def os_release(path="/etc/os-release"):
    """ The fields of /etc/os-release (ID, VERSION_ID, ID_LIKE, UBUNTU_CODENAME...), or {} when unreadable. """
    fields = {}
    try:
        with open(path) as handle:
            for line in handle:
                key, sep, value = line.strip().partition("=")
                if sep:
                    fields[key] = value.strip().strip('"').strip("'")
    except OSError:
        pass
    return fields


def package_for(version, release=None, machine=None, which=shutil.which):
    """ {"kind": "deb" | "rpm", "file": the path on UCSF's server} of the package for this machine, or None when
    UCSF makes none for it (or the tools to unpack it are missing): flatpak is used then. """
    release = os_release() if release is None else release
    machine = machine or platform.machine()
    if machine not in ("x86_64", "amd64"):
        return None
    ids = [release.get("ID", "").lower()] + release.get("ID_LIKE", "").lower().split()

    ubuntu = None
    if ids[0] == "ubuntu":
        ubuntu = release.get("VERSION_ID", "")
    elif release.get("UBUNTU_CODENAME"):
        ubuntu = UBUNTU_CODENAMES.get(release["UBUNTU_CODENAME"].lower())
    elif ids[0] == "debian":
        ubuntu = DEBIAN.get(release.get("VERSION_ID", "").split(".")[0])
    if ubuntu in UBUNTU:
        if not which("dpkg-deb"):
            return None
        return {"kind": "deb", "file": DEB_FILE.format(version=version, folder=UBUNTU[ubuntu],
                                                         tag="ubuntu" + ubuntu)}

    if any(name in REDHAT_IDS for name in ids) and ids[0] != "fedora":
        found = REDHAT.get(release.get("VERSION_ID", "").split(".")[0])
        if found and which("rpm2cpio") and which("cpio"):
            return {"kind": "rpm", "file": RPM_FILE.format(version=version, folder=found[0], tag=found[1])}
    return None


def unpack(package, destination):
    """ The files of the package in destination, as they would be installed under / . """
    if os.path.isdir(destination):
        shutil.rmtree(destination)
    os.makedirs(destination)
    if package.endswith(".deb"):
        subprocess.run(["dpkg-deb", "-x", package, destination], check=True)
    else:
        rpm = subprocess.Popen(["rpm2cpio", os.path.abspath(package)], stdout=subprocess.PIPE)
        subprocess.run(["cpio", "-idm", "--quiet"], stdin=rpm.stdout, cwd=destination, check=True)
        rpm.stdout.close()
        if rpm.wait():
            raise subprocess.CalledProcessError(rpm.returncode, "rpm2cpio")


def find_binary(root):
    """ The ChimeraX program inside the unpacked package (a file, not the /usr/bin link to it), relative to root. """
    found = []
    for folder, _, files in os.walk(root):
        if "ChimeraX" in files and os.path.basename(folder) == "bin":
            path = os.path.join(folder, "ChimeraX")
            if os.path.isfile(path) and not os.path.islink(path):
                found.append(path)
    if not found:
        raise RuntimeError("ChimeraX was not found in the package")
    return os.path.relpath(sorted(found, key=len)[0], os.path.dirname(root))


def parse_depends(text):
    """ The packages a Depends field names: for "a | b", the alternatives in order. """
    groups = []
    for item in text.split(","):
        names = [re.sub(r"\s*\(.*\)", "", name).split(":")[0].strip() for name in item.split("|")]
        names = [name for name in names if name]
        if names:
            groups.append(names)
    return groups


def _deb_installed(name, run=subprocess.run):
    result = run(["dpkg-query", "-W", "-f=${Status}", name], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                 universal_newlines=True)
    return result.returncode == 0 and "install ok installed" in result.stdout


def _deb_depends(package, run=subprocess.run):
    result = run(["dpkg-deb", "-f", package, "Depends"], stdout=subprocess.PIPE, universal_newlines=True,
                 check=True)
    return parse_depends(result.stdout)


def missing_libraries(package, installed=_deb_installed, depends=_deb_depends):
    """ The libraries the package needs that the machine lacks: only lib* packages, which can be used from a folder
    of their own; programs (ffmpeg, xdg-utils) are only told, as ChimeraX runs without them. """
    missing, optional = [], []
    for alternatives in depends(package):
        if any(installed(name) for name in alternatives):
            continue
        name = alternatives[0]
        (missing if name.startswith("lib") else optional).append(name)
    return missing, optional


def fetch_libraries(package, folder, installed=_deb_installed, depends=_deb_depends, run=subprocess.run):
    """ Gets, without sudo, the libraries the package needs and the machine lacks (and the ones those need, in
    turn) with apt-get download, and unpacks them in folder. Returns (got, not got, programs left out). """
    missing, optional = missing_libraries(package, installed, depends)
    got, failed, seen = [], [], set()
    work = os.path.join(folder, "debs")
    while missing:
        name = missing.pop(0)
        if name in seen:
            continue
        seen.add(name)
        os.makedirs(work, exist_ok=True)
        before = set(os.listdir(work))
        result = run(["apt-get", "download", name], cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                     universal_newlines=True)
        new = sorted(set(os.listdir(work)) - before)
        if result.returncode != 0 or not new:
            failed.append(name)
            continue
        deb = os.path.join(work, new[0])
        unpack_into = run(["dpkg-deb", "-x", deb, folder])
        if getattr(unpack_into, "returncode", 0):
            failed.append(name)
            continue
        got.append(name)
        more, _ = missing_libraries(deb, installed, depends)
        missing.extend(lib for lib in more if lib not in seen)
    shutil.rmtree(work, ignore_errors=True)
    return got, failed, optional


def write_launcher(folder, binary):
    os.makedirs(os.path.join(folder, "bin"), exist_ok=True)
    path = os.path.join(folder, "bin", "ChimeraX")
    with open(path, "w") as handle:
        handle.write(LAUNCHER.format(binary=binary))
    os.chmod(path, 0o755)
    return path


def install(version, package, folder):
    """ Unpacks the downloaded package in folder, completes the system libraries and writes the launcher. """
    folder = os.path.abspath(folder)
    print("Unpacking %s in %s" % (package, folder))
    root = os.path.join(folder, "cx")
    unpack(package, root)
    binary = find_binary(root)
    libraries = os.path.join(folder, "syslibs")
    if os.path.isdir(libraries):
        shutil.rmtree(libraries)
    if package.endswith(".deb") and shutil.which("apt-get"):
        got, failed, optional = fetch_libraries(package, libraries)
        if got:
            print("System libraries ChimeraX needs, got without sudo: %s" % ", ".join(got))
        if failed:
            print("System libraries that could not be got (ask an administrator to install them): %s"
                  % ", ".join(failed))
        if optional:
            print("Programs not installed, ChimeraX runs without them: %s" % ", ".join(optional))
    launcher = write_launcher(folder, binary)
    os.remove(package)
    print("ChimeraX %s ready: %s" % (version, launcher))


if __name__ == "__main__":
    if len(sys.argv) != 5 or sys.argv[1] != "install":
        print("usage: python distro_package.py install <version> <package file> <installation folder>")
        sys.exit(2)
    try:
        install(sys.argv[2], sys.argv[3], sys.argv[4])
    except Exception as error:
        print("ChimeraX could not be installed from %s: %s" % (sys.argv[3], error))
        sys.exit(1)
