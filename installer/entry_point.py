"""Entry point of the packaged application. PyInstaller needs a script, not a module.

``--fold-worker IN OUT`` makes the program the process that folds a secondary structure
(``gui/structure_run.py``); it then loads neither Qt nor the window.
"""

import sys

if sys.argv[1:2] == ["--fold-worker"]:
    from core.analysis.structure import main as fold

    sys.exit(fold(sys.argv[2:]))

from gui.app import main

sys.exit(main())
