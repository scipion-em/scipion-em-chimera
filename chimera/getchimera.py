import sys

import os
from urllib import request, parse
import re

# The license was accepted beforehand (e.g. on a web page), so no window is shown. Same name as in flatpak.py,
# which this script cannot import (it is run on its own)
LICENSE_VARIABLE = "CHIMERA_LICENSE_ACCEPTED"

DOMAIN = "https://www.cgl.ucsf.edu"
LICENSE_URL = DOMAIN + "/chimerax/cgi-bin/secure/chimerax-get.py"


def getTgz(version, file=None):
    """ The name the download is saved with: the flatpak, or the package given (its path on UCSF's server). """
    if file:
        return os.path.basename(file)
    return 'ChimeraX-%s.flatpak' % version


def getFile(version, file=None):
    # Examples:
    #    https://www.rbvi.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.1/linux/ChimeraX-1.1.tar.gz
    #    https://www.rbvi.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.2/linux/ChimeraX-1.2.5.tar.gz
    #    ...?file=1.12/ubuntu-24.04/ucsf-chimerax_1.12ubuntu24.04_amd64.deb (a package of a Linux distribution)
    if file:
        return file
    file = ".".join(version.split(".")[:3])
    return '%s/flatpak/' % file + getTgz(version)


def getLicenseURLwithFile(version, file=None):
    license = LICENSE_URL + '?file=' + getFile(version, file)
    return license


# http://www.rbvi.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.1/linux/ChimeraX-1.1.tar.gz
# https://www.cgl.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py?file=1.11.1/flatpak/ChimeraX-1.11.1.flatpak

def getLicenseHTML(version, file=None):
    """ The license page, without its styles and scripts. """
    licenseHTML = request.urlopen(getLicenseURLwithFile(version, file)).read().decode()
    licenseHTML = re.sub("<style.*/style>", "", licenseHTML, flags=re.DOTALL)
    return re.sub("<script.*/script>", "", licenseHTML, flags=re.DOTALL)


def downloadAccepted(version, file=None):
    """ Accept the license on UCSF's page and download the flatpak (or the package given). """
    TGZ = getTgz(version, file)
    data = {"file": getFile(version, file), "choice": "Accept"}
    data = parse.urlencode(data).encode()
    req = request.Request(LICENSE_URL, data)
    resp = request.urlopen(req).read().decode('utf-8')
    # Get the download url
    match = re.search('url=(.*)"', resp)
    if not match:
        raise Exception("Response does not contain expected pattern: %s" % resp)

    downloadUrl = match.group(1)
    downloadUrl = DOMAIN + downloadUrl
    print("Downloading chimera from " + downloadUrl)
    return os.system('wget "%s"  --progress=bar -c -O %s' % (downloadUrl, TGZ))


def getChimeraX(version, file=None):

    print("Getting %s version" % version)
    TGZ = getTgz(version, file)

    if os.path.exists(TGZ):
        print(TGZ, " found. Skipping download.")
        sys.exit()

    if os.environ.get(LICENSE_VARIABLE, "").strip().lower() in ("1", "yes", "true"):
        print("ChimeraX license accepted beforehand.")
        sys.exit(1 if downloadAccepted(version, file) else 0)

    import tkinter as tk
    from tk_html_widgets import HTMLLabel

    def licenceAccepted():
        """ Called when licence has been accepted"""

        root.destroy()
        downloadAccepted(version, file)
        sys.exit()

    licenseHTML = getLicenseHTML(version, file)

    root = tk.Tk()
    root.title("ChimeraX Binary Installation: License Page")
    frame = root
    frame.rowconfigure(0, weight=1)
    html_label = HTMLLabel(frame, html=licenseHTML)
    html_label.grid(row=0, column=0, sticky="news")
    html_label.fit_height()

    acceptButton = tk.Button(frame, text="Accept", command=licenceAccepted)
    acceptButton.grid(row=1, column=0, sticky="s")

    root.mainloop()

    print("License not accepted.")
    sys.exit(1)


if __name__ == '__main__':
    try:
        if len(sys.argv) not in (2, 3):
            print("must pass version to download:  1.1 or 1.2,... and, optionally, the file on UCSF's server")
            sys.exit(2)
        version = sys.argv[1]
        getChimeraX(version, sys.argv[2] if len(sys.argv) == 3 else None)
    except Exception as e:
        print("There was an error trying to launch Chimera license agreement page (%s)" % str(e))
        print('Please, follow this link (https://github.com/scipion-em/scipion-em-chimera) for instructions to connect Scipion with ChimeraX' )
