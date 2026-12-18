#!/usr/bin/env python3
"""Check the vector field on the front hemisphere of an axial oscillator."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "Tools" / "VectorTHz"))

from examples.radial import check_file

if __name__ == "__main__":
    metrics, _ = check_file(Path("diags/reducedfiles/rad.txt"))
    print(json.dumps(metrics, indent=2, allow_nan=False))
