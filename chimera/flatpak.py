""" Auxiliary functions to handle flatpak installation and check if the application is installed. """
import os
import subprocess


def is_installed(app_id):
    """ Whether the application is installed, for this user or for the whole system (flatpak info looks at both). """
    try:
        result = subprocess.run(
            ["flatpak", "info", app_id],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL
        )
    except OSError:  # no flatpak
        return False
    return result.returncode == 0


def install_flatpak(package):
    subprocess.run(
        ["flatpak", "install", "--user", "-y", "--noninteractive", package],
        check=True
    )

# Installing without anyone at a terminal (e.g. from a web page): who it is installed for and that ChimeraX's
# license was accepted are given beforehand in these variables, and nothing is asked
SCOPE_VARIABLE = "CHIMERA_INSTALL_SCOPE"
LICENSE_VARIABLE = "CHIMERA_LICENSE_ACCEPTED"
SCOPES = ("user", "system")


def given_install_scope():
    """ "user" or "system" when given beforehand, else None (it is asked). """
    scope = os.environ.get(SCOPE_VARIABLE, "").strip().lower()
    return scope if scope in SCOPES else None


def license_accepted_beforehand():
    return os.environ.get(LICENSE_VARIABLE, "").strip().lower() in ("1", "yes", "true")


def ask_install_scope():
    while True:
        answer = input(
            "Installation type:\n"
            "  1) User (--user, only for current user)\n"
            "  2) System-wide (all users, needs sudo)\n"
            "Choose [1/2]: "
        ).strip()

        if answer == "1":
            return "user"
        elif answer == "2":
            return "system"

        print("Invalid choice. Please enter 1 or 2.\n")
