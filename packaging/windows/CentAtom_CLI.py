"""Console CLI entrypoint for centatom-cli.exe on Windows CMD / PowerShell."""

import multiprocessing
import sys

from centatom.cli import main


if __name__ == "__main__":
    multiprocessing.freeze_support()
    raise SystemExit(main(sys.argv[1:]))
