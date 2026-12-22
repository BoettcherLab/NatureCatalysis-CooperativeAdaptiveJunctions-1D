"""Run all numerical studies and regression tests using the current Python environment."""

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    """Run the studies in dependency order and stop if a calculation or check fails."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--outdir",
        type=Path,
        default=ROOT / "reproduced_output/full_suite",
        help="Parent of the publication, BB and convergence result folders",
    )
    out = ap.parse_args().outdir.resolve()
    publication = out / "publication"
    if publication.exists() and (not publication.is_dir() or any(publication.iterdir())):
        ap.error(f"{publication} already contains results. Choose a new --outdir.")
    # Small linear systems dominate the collocation solves. One BLAS thread
    # avoids oversubscription on workstations with many CPU cores.
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONUNBUFFERED": "1"}
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env.setdefault(name, "1")
    steps = [
        (
            "Transport and parameter sweeps",
            "code/reproduce.py",
            "--full-sweeps",
            "--diagnostics",
            "--outdir",
            publication,
        ),
        ("Figure 2 and Table S8", "code/check_figure2a.py", "--outdir", publication),
        (
            "BB reverse current",
            "code/BB_schottky_loadline_solver.py",
            "--outdir",
            out / "BB_loadline",
        ),
        ("BB spatial profiles", "code/BB_profile_validation.py", "--outdir", out / "BB_profiles"),
        (
            "Mesh refinement and quadrature",
            "code/validate_convergence.py",
            "--outdir",
            out / "convergence",
        ),
        ("Regression tests", "-m", "unittest", "discover", "-s", "tests", "-v"),
    ]
    for i, (label, *args) in enumerate(steps, 1):
        print(f"\n[{i}/{len(steps)}] {label}", flush=True)
        result = subprocess.run([sys.executable, *args], cwd=ROOT, env=env, check=False)
        if result.returncode:
            raise SystemExit(f"{label} failed. See the error above.")
    print(f"\nAll checks passed. Results in {out}")


if __name__ == "__main__":
    main()
