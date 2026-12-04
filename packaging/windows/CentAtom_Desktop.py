"""Windows portable desktop launcher for CentAtom (GUI by default on double-click, CLI when args passed)."""

import multiprocessing
import sys

from centatom.cli import main


if __name__ == "__main__":
    multiprocessing.freeze_support()
    argv = sys.argv[1:] if len(sys.argv) > 1 else ["gui"]
    raise SystemExit(main(argv))
