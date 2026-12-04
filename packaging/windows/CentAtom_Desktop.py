"""Windowless Windows GUI launcher for CentAtom.exe (zero black console window!)."""

import multiprocessing
from pathlib import Path
import sys
import tempfile


def _redirect_null_stdio():
    log_path = Path(tempfile.gettempdir()) / "CentAtom_Desktop.log"
    if sys.stdout is None or sys.stderr is None:
        handle = open(log_path, "a", encoding="utf-8", errors="replace", buffering=1)
        if sys.stdout is None:
            sys.stdout = handle
        if sys.stderr is None:
            sys.stderr = handle


if __name__ == "__main__":
    multiprocessing.freeze_support()
    _redirect_null_stdio()
    from centatom.cli import main

    argv = sys.argv[1:] if len(sys.argv) > 1 else ["gui"]
    raise SystemExit(main(argv))
