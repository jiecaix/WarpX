"""Run a single WarpX input in a new, isolated directory."""

import os
import subprocess


def run_warpx(exe, deck, target, threads):
    target.mkdir(parents=True, exist_ok=False)
    (target / "inputs").write_text(deck, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    env.pop("AMREX_INPUTS_FILE_PREFIX", None)
    with (target / "run.log").open("w") as log:
        cmd = [str(exe), "inputs", "amrex.abort_on_unused_inputs=1"]
        proc = subprocess.run(
            cmd, cwd=target, env=env, stdout=log, stderr=subprocess.STDOUT
        )
    if proc.returncode:
        raise RuntimeError(
            f"WarpX failed with exit code {proc.returncode}. See {target / 'run.log'}"
        )
    return target / "diags/reducedfiles/rad.txt"
