#!/usr/bin/env python3
"""Assignment 4 - Build a mini antigen-antibody complex database (CPU only).

Thin wrapper so this folder runs like the others; the real code lives in the
aacdb_lite/ package. Equivalent to:  python -m aacdb_lite <command> ...

Run:
    python solution.py build            # download + build from pdb_ids.txt
    python solution.py stats
    python solution.py query --antigen lysozyme
    python solution.py show 1VFB_BA_C
    python solution.py export
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from aacdb_lite.cli import main  # noqa: E402

if __name__ == "__main__":
    main()
