#!/usr/bin/env python3
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from preflight import check

if __name__ == "__main__":
    try:
        check()
        print("Preflight passed")
    except RuntimeError as exc:
        sys.exit(str(exc))
