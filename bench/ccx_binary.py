"""The solver binaries (reference ccx and cgx, the ccx-rs release build), shared by the bench
harnesses and scripts/."""

import re
import subprocess
from pathlib import Path

DEFAULT_CCX = Path.home() / "micromamba/envs/calculix-bench/bin/ccx"
# The direct solver the calculix-bench ccx is built with; speed ratios are against it.
DEFAULT_CCX_SOLVER = "SPOOLES"
DEFAULT_CGX = Path.home() / "src/cgx/CalculiX/cgx_2.24/src/cgx"
CCX_RS = Path(__file__).resolve().parent.parent / "target/release/ccx-rs"


def ccx_version(ccx):
    """Version reported by `ccx -v` (e.g. "2.24"), or None if it cannot be determined.
    ccx -v exits non-zero, so the exit code is ignored."""
    try:
        out = subprocess.run([str(ccx), "-v"], capture_output=True, text=True).stdout
    except OSError:
        return None
    match = re.search(r"Version\s+(\S+)", out)
    return match.group(1) if match else None
