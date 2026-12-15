"""Entry point of the packaged application. PyInstaller needs a script, not a module."""

import sys

from gui.app import main

sys.exit(main())
