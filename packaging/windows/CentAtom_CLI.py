"""Unified entrypoint for centatom-engine.exe (handles both console CLI and CREATE_NO_WINDOW GUI)."""

import multiprocessing
from pathlib import Path
import sys
import tempfile


def _guard_windows_stdio():
    for attr in ("stdout", "stderr"):
        st = getattr(sys, attr, None)
        broken = st is None
        if not broken:
            try:
                st.write("")
                st.flush()
            except Exception:
                broken = True
        if broken:
            log_path = Path(tempfile.gettempdir()) / "CentAtom_Desktop.log"
            handle = open(log_path, "a", encoding="utf-8", errors="replace", buffering=1)
            setattr(sys, attr, handle)


if __name__ == "__main__":
    multiprocessing.freeze_support()
    _guard_windows_stdio()
    from centatom.cli import main

    raise SystemExit(main(sys.argv[1:]))
