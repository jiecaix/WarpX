#!/usr/bin/env python3
"""Check one axial, uniform-field single-electron run against discrete Boris motion."""

import argparse
import json
import sys
from pathlib import Path

# CTest runs in the test output directory and passes the source script by path.
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "Tools" / "VectorTHz"))

from examples.cyclotron.check import check_file


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("polarity", choices=("minus", "plus"), help="sign of Bz")
    args = parser.parse_args()
    sign = 1 if args.polarity == "plus" else -1
    metrics = check_file(Path("diags/reducedfiles/rad.txt"), sign)
    print(json.dumps(metrics, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
