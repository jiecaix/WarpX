"""Execute real WarpX runs for the cyclotron and coherent tile checks."""

import argparse
import json
import os
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
from vthz import analyze, read_screen
from vthz.reversal import compare

from .check import N, R, check, check_file

INPUTS = Path(__file__).resolve().parents[4] / "Examples/Tests/time_domain_radiation"
PREFIX = "inputs_test_3d_time_domain_radiation_cyclotron_"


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


def tiles(deck, filtered):
    """Four boxes, one electron per box, same retarded phase on +z."""
    before, particle = deck.split("electron.injection_style =", 1)
    _, after = particle.split("electron.do_not_deposit", 1)
    before = before.replace(
        "amr.n_cell = 8 8 8", "amr.n_cell = 16 16 8\namr.max_grid_size = 8"
    )
    deck = (
        before
        + """electron.injection_style = MultipleParticles
electron.multiple_particles_pos_x = -5.e-5 5.e-5 -5.e-5 5.e-5
electron.multiple_particles_pos_y = -5.e-5 -5.e-5 5.e-5 5.e-5
electron.multiple_particles_pos_z = 0 0 0 0
electron.multiple_particles_ux = 0.1 0.1 0.1 0.1
electron.multiple_particles_uy = 0 0 0 0
electron.multiple_particles_uz = 0 0 0 0
electron.multiple_particles_weight = 1 2 3 4
electron.do_not_deposit"""
        + after
    )
    deck = deck.replace("1025:1025", "205:1025:205")
    if filtered:
        deck = deck.replace("rad.reset_after_output = 0", "rad.reset_after_output = 1")
        deck += '\nrad.filter.function(t,x,y,z,ux,uy,uz) = "x > 0.0"\n'
    return deck


def run(exe, out, check_tiles=False, angular=False):
    exe = Path(exe).resolve(strict=True)
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=False)
    metrics = {}
    fields = {}
    for name, sign in [("plus", 1), ("minus", -1)]:
        deck = (INPUTS / (PREFIX + name)).read_text(encoding="utf-8")
        file = run_warpx(exe, deck, out / name, 1)
        metrics[name] = check_file(file, sign)
        if check_tiles and sign == 1:
            for filtered, weight in [(False, 10.0), (True, 6.0)]:
                kind = "increments" if filtered else "cumulative"
                raw = run_warpx(exe, tiles(deck, filtered), out / kind, 4)
                s = read_screen(raw, mode=kind, shape=(N + 1, 1, 1))
                if s.steps != (204, 409, 614, 819, 1024):
                    raise ValueError(f"Unexpected frame sequence {s.steps}")
                normalized = replace(s, E=s.E / weight)
                metrics[kind] = dict(
                    weight_sum=weight,
                    normalized_max_error=check(normalized, 1)["max_error_over_E0"],
                )
        if angular:
            cone = deck.replace("rad.n_theta = 1", "rad.n_theta = 9").replace(
                "rad.theta_max = 0", "rad.theta_max = 0.4"
            )
            cone = cone.replace("rad.n_phi = 1", "rad.n_phi = 17").replace(
                "rad.phi_max = 0", "rad.phi_max = 6.283185307179586"
            )
            file = run_warpx(exe, cone, out / (name + "_cone"), 1)
        s = read_screen(file, shape=(N + 1, 9, 17) if angular else (N + 1, 1, 1))
        z = analyze(s.t, s.theta, s.phi, s.E, R, fmax=5.0e12)
        if z["parseval_rel"] > 1.0e-12 or z["radial_fraction"] > 1.0e-12:
            raise ValueError("Transversality or Parseval check failed")
        fields[name] = z
        np.savez_compressed(out / (name + ".npz"), **z)
    parity = compare(fields["plus"], fields["minus"])
    k = int(np.argmin(abs(parity["f_Hz"] - 1.0e12)))
    odd = float(parity["normalized_S3_odd"][k, 0, 0])
    if not odd < -0.999:
        raise ValueError("Unexpected handedness at 1 THz on axis")
    metrics["normalized_S3_odd_axis"] = odd
    np.savez_compressed(out / "parity.npz", **parity)
    text = json.dumps(metrics, indent=2, allow_nan=False)
    (out / "validation.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("out", type=Path, help="new output directory (must not exist)")
    parser.add_argument(
        "--tiles",
        action="store_true",
        help="check four weighted charges and two output modes",
    )
    parser.add_argument(
        "--angular", action="store_true", help="also simulate two 9 x 17 forward cones"
    )
    args = parser.parse_args()
    run(args.executable, args.out, args.tiles, args.angular)
