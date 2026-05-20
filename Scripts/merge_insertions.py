#! /usr/bin/env python3

if __name__ == "__main__":
    from pathlib import Path
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from tepid.cohort.merge_insertions import main

    raise SystemExit(main())
