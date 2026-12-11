"""run_official_check.py - run the problem's official checker, unchanged, on Windows.

Usage:  python -I run_official_check.py CHECK_PY SUBMISSION_FOLDER

The official check.py opens its inputs with two POSIX-only flags (os.O_NONBLOCK, os.O_NOFOLLOW) that do not
exist on Windows. This wrapper defines them when they are missing (O_NONBLOCK -> O_BINARY, so that the file
is read byte for byte as on POSIX; O_NOFOLLOW -> 0) and then runs the file as a script with the same
arguments. Nothing else is changed. The checker is not part of this project and is not distributed with it.
"""
import os
import runpy
import sys


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: python -I run_official_check.py CHECK_PY SUBMISSION_FOLDER")
    check, submission = sys.argv[1], sys.argv[2]
    if not hasattr(os, "O_NONBLOCK"):
        os.O_NONBLOCK = getattr(os, "O_BINARY", 0)
    if not hasattr(os, "O_NOFOLLOW"):
        os.O_NOFOLLOW = 0
    sys.argv = [check, submission]
    runpy.run_path(check, run_name="__main__")


if __name__ == "__main__":
    main()
