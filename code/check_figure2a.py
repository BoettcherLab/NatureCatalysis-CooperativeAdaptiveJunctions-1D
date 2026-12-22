#!/usr/bin/env python3
"""Compare calculated profiles and operating points with Figure 2 and Table S8.

The reference artwork supplies the axes, marker positions and curve vertices.
The PDF path indices refer to the original vector file in verification/."""

import argparse
import json
import re
from pathlib import Path

import fitz
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAGS = ["AA", "AB", "BA", "BB"]


def compare_table(tex, states, operating):
    """Use the printed precision of each cell, including trailing zeros."""
    if r"\label{tab:architectures}" not in tex:
        raise ValueError("Expected the Table S8 label tab:architectures")
    table = tex.split(r"\label{tab:architectures}")[1].split(r"\end{tabular}")[0]
    rows = [r.split("&") for r in table.split(r"\\") if "&" in r]
    if (
        len(rows) != 12
        or [s.strip() for s in rows[0][1:]] != TAGS
        or any(len(r) != 5 for r in rows)
    ):
        raise ValueError("Unexpected Table S8 layout or architecture order")
    out = []
    for k, (source, key) in enumerate(
        [
            (states, "V_cat_HER_V_vs_RHE"),
            (states, "V_cat_OER_V_vs_RHE"),
            (states, "Delta_V_cat_V"),
            (None, "exceeds_1.229_V"),
            (None, "forward_OWS"),
            (operating, "J_OWS_mA_cm2"),
            (operating, "E_cat_HER_eV"),
            (operating, "E_cat_OER_eV"),
            (operating, "Delta_V_cat_V"),
        ],
        3,
    ):
        for tag, cell in zip(TAGS, rows[k][1:], strict=True):
            target = re.sub(r"\\revision|[{}$\s]", "", cell)
            if source is None:
                cond = (
                    states.at[tag, "Delta_V_cat_V"] > 1.229
                    if k == 6
                    else tag in operating.index and operating.at[tag, "J_OWS_mA_cm2"] > 0
                )
                actual = "yes" if cond else "no"
                passed = actual == target
            elif target == "---":
                passed = tag not in source.index
                actual = "---" if passed else str(source.at[tag, key])
            else:
                actual = float(source.at[tag, key])
                decimals = len(target.partition(".")[2])
                passed = f"{actual:.{decimals}f}" == target.lstrip("+")
            out.append(
                dict(
                    architecture=tag,
                    row=k,
                    quantity=key,
                    printed=target,
                    calculated=actual,
                    passed=passed,
                )
            )
    return pd.DataFrame(out)


def compare_figure(pdf, data, states):
    """Compare Pt-referenced profiles and contact levels against the five panels of Figure 2a."""
    with fitz.open(pdf) as doc:
        page = doc[0]
        paths = page.get_drawings()
        labels = re.findall(r"Voc=([0-9.]+)V", "".join(page.get_text().split()))
    if len(paths) < 205:
        raise ValueError("Use verification/Figure_2.pdf with its original vector paths.")
    if len(labels) != 4:
        raise ValueError("The four Figure 2a voltage labels were not found")
    # Calibrate from the 0 and +1 eV ticks. PDF y increases downwards.
    zero = paths[108]["items"][0][1].y
    scale = zero - paths[110]["items"][0][1].y
    if not 41 < scale < 42:
        raise ValueError("Unexpected PDF axis calibration")
    errors, levels = [], []
    for j, tag in enumerate(["dark"] + TAGS):
        if j == 0:
            f = pd.read_csv(data / "AA_dark_equilibrium_profile.csv")
            for other in TAGS[1:]:
                alt = pd.read_csv(data / f"{other}_dark_equilibrium_profile.csv")
                np.testing.assert_allclose(f.iloc[:, :5], alt.iloc[:, :5], atol=1e-8, rtol=0)
            h, dv, indices = 0.0, 0.0, [7, 7, 8, 9]
            markers = [(10, "Pt", 0.0), (11, "CoOx", 0.0)]
        else:
            f = pd.read_csv(data / f"{tag}_open_circuit_profile.csv")
            h, dv = states.loc[tag, ["V_cat_HER_V_vs_RHE", "Delta_V_cat_V"]]
            base = 22 + 15 * (j - 1)
            indices = range(base, base + 4)
            markers = [
                (base + 4, "Pt", 0.0),
                (base + 5, "CoOx", -dv),
                (base - 4, "HER", h),
                (base - 3, "OER", h - 1.229),
            ]
            if labels[j - 1] != f"{dv:.3f}":
                raise ValueError(f"{tag}: voltage label mismatch")
        for idx, name, target in markers:
            drawn = (zero - paths[idx]["items"][0][1].y) / scale
            levels.append(
                dict(
                    panel=tag,
                    level=name,
                    drawn_eV=drawn,
                    calculated_eV=target,
                    passed=abs(drawn - target) < 2e-5,
                )
            )
        for idx, key in zip(indices, ["E_Fn_eV", "E_Fp_eV", "E_CB_eV", "E_VB_eV"]):
            segments = paths[idx]["items"]
            if any(seg[0] != "l" for seg in segments):
                raise ValueError(f"Expected a polyline at path {idx}")
            xy = np.array([segments[0][1]] + [seg[2] for seg in segments])
            x = (xy[:, 0] - xy[0, 0]) / (xy[-1, 0] - xy[0, 0])
            if np.any(np.diff(x) <= 0) or abs(f.x_um.iloc[-1] - 1.0) > 1e-9:
                raise ValueError("Unexpected profile domain")
            drawn = (zero - xy[:, 1]) / scale
            # E_cat,HER = -V_HER in eV. Figure 2a uses the Pt energy zero.
            energy = f[key].to_numpy() + h
            dev = np.max(np.abs(drawn - np.interp(x, f.x_um, energy)))
            dense = np.max(np.abs(energy - np.interp(f.x_um, x, drawn))) * scale
            half = paths[idx]["width"] / 2
            errors.append(
                dict(
                    panel=tag,
                    quantity=key,
                    vertices=len(x),
                    max_vertex_difference_eV=dev,
                    max_vertical_difference_pt=dense,
                    half_stroke_pt=half,
                    passed=dev < 2e-4 and dense < half,
                )
            )
    return pd.DataFrame(errors), pd.DataFrame(levels)


def compare_points(pdf, states, operating):
    """Check both coordinates and the printed values of every Figure 2b point.

    These path numbers are specific to the archived vector artwork. Calibrate
    each axis from its ticks, independently of any modeled values.
    """
    with fitz.open(pdf) as doc:
        page = doc[0]
        paths = page.get_drawings()
        labels = "".join(page.get_text().split()).replace("−", "-")
    x0 = paths[180]["rect"].x0
    xscale = (paths[192]["rect"].x0 - x0) / 3.0
    y0 = paths[75]["rect"].y0
    yscale = y0 - paths[80]["rect"].y0
    if not (89 < xscale < 90 and 174 < yscale < 176):
        raise ValueError("Unexpected Figure 2b axes")
    rows = []
    for i, name in enumerate(TAGS + ["BA", "AA"], start=88):
        oc = i < 92
        data = states if oc else operating
        voltage = data.at[name, "Delta_V_cat_V"]
        current = data.at[name, "J_sem_mA_cm2" if oc else "J_OWS_mA_cm2"]
        rect = paths[i]["rect"]
        drawn_v = ((rect.x0 + rect.x1) / 2 - x0) / xscale
        drawn_j = (y0 - (rect.y0 + rect.y1) / 2) / yscale
        if oc:
            label = f"{name}Voc{voltage:.3f}V"
        else:
            digits = 2 if name == "AA" else 3
            label = f"{name}OWS{voltage:.3f}V{current:.{digits}f}mAcm-2"
        rows.append(
            dict(
                architecture=name,
                state="open_circuit" if oc else "forward_OWS",
                plotted_V=drawn_v,
                calculated_V=voltage,
                plotted_mA_cm2=drawn_j,
                calculated_mA_cm2=current,
                label_matches=label in labels,
                passed=(
                    abs(drawn_v - voltage) < 2e-5
                    and abs(drawn_j - current) < 2e-5
                    and label in labels
                ),
            )
        )
    return pd.DataFrame(rows)


def main():
    """Read completed results and report each comparison in CSV and JSON format."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--outdir", type=Path, default=ROOT / "reproduced_output/full")
    p.add_argument("--figure", type=Path, default=ROOT / "verification/Figure_2.pdf")
    p.add_argument("--si", type=Path, default=ROOT / "verification/Table_S8.tex")
    args = p.parse_args()
    data = args.outdir / "data"
    dest = args.outdir / "validation"
    if not (data / "selected_catalyst_off_states.csv").is_file():
        p.error(f'Run reproduce.py --outdir "{args.outdir}" before checking this directory.')
    states = pd.read_csv(data / "selected_catalyst_off_states.csv", index_col="architecture")
    operating = pd.read_csv(data / "operating_states.csv", index_col="architecture")
    if list(states.index) != TAGS or list(operating.index) != ["AA", "BA"]:
        raise ValueError("Unexpected architecture set")
    table = compare_table(args.si.read_text(encoding="utf-8"), states, operating)
    curves, levels = compare_figure(args.figure, data, states)
    points = compare_points(args.figure, states, operating)
    results = {
        "table_S8": table,
        "figure_2a_profiles": curves,
        "figure_2a_levels": levels,
        "figure_2b_points": points,
    }
    dest.mkdir(parents=True, exist_ok=True)
    for name, df in results.items():
        df.to_csv(dest / (name + ".csv"), index=False)
    summary = {k: dict(passed=int(v.passed.sum()), total=len(v)) for k, v in results.items()}
    summary.update(
        max_vertex_difference_eV=float(curves.max_vertex_difference_eV.max()),
        max_vertical_difference_pt=float(curves.max_vertical_difference_pt.max()),
        max_abs_Jsem_A_m2=float(states.J_sem_mA_cm2.abs().max() * 10),
        all_passed=all(v.passed.all() for v in results.values()),
    )
    report = json.dumps(summary, indent=2)
    print(report)
    (dest / "figure_2a_table_S8.json").write_text(report + "\n")
    if not summary["all_passed"]:
        raise SystemExit("Comparison failed. See validation CSVs.")


if __name__ == "__main__":
    main()
