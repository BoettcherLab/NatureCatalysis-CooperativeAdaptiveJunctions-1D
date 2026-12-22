#!/usr/bin/env python3
"""Calculate Figure 2, Table S8 and the numerical panels of Figures S15–S18.

The default run solves the four dark and illuminated open-circuit states
and the two forward operating points. It reads the parameter sweeps from
data/reference. Use --full-sweeps to solve those grids and --diagnostics
to evaluate the separate BB hydrogen oxidation and oxygen reduction load."""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from dataclasses import asdict, replace
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from AA_thickness_sweep import run_thickness
from cooperative_adaptive_junction_simulator import (
    BBLoadLineSolver,
    CooperativeAdaptiveJunction,
    FacetConfig,
    FaradaicConfig,
    ModelParams,
    _continue_intensity_from_state,
    _gauge_shift_seed,
    _map_solution_seed_between_intensities,
    facet_from_mean_delta,
    solve_adaptive_case,
    solve_ba_finite_current,
    solve_bb_control,
)
from publication_data import (
    REFERENCE,
    ROOT,
    convert_profile,
    convert_sweep,
    export_reference_tables,
    state_row,
)
from scipy.optimize import brentq, root
from validation_checks import audit_state


def write_json(path: Path, obj):
    """Write machine-readable metadata; Python/NumPy scalars are normalized."""

    def convert(x):
        """Convert NumPy values and paths to JSON-compatible data."""
        if isinstance(x, np.generic):
            return x.item()
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, Path):
            return str(x)
        raise TypeError(type(x).__name__)

    path.write_text(json.dumps(obj, indent=2, default=convert) + "\n")


def compare_sweep(new: pd.DataFrame, reference: pd.DataFrame, keys: list[str], group: str):
    """Match parameter coordinates and compare equal physical quantities in SI units."""
    fields = [
        "J_OWS_mA_cm2",
        "Delta_V_cat_V",
        "J_gen_mA_cm2",
        "J_contact_mA_cm2",
        "J_SRH_mA_cm2",
        "Delta_E_F_center_eV",
    ]
    comparisons = []
    if len(new) != len(reference) or new.duplicated(keys).any():
        raise RuntimeError(f"{group}: incomplete or duplicated parameter grid")
    for idx, r in new.iterrows():
        mask = np.ones(len(reference), dtype=bool)
        for key in keys:
            mask &= np.isclose(reference[key], r[key], rtol=1e-10, atol=1e-12)
        if mask.sum() != 1:
            raise RuntimeError(
                f"{group}: nonunique/missing reference point {[r[k] for k in keys]}"
            )
        old = reference[mask].iloc[0]
        for field in fields:
            if field not in old or pd.isna(old[field]):
                continue
            if field not in r or not np.isfinite(r[field]):
                raise RuntimeError(f"{group}: missing numerical result for {field} at row {idx}")
            difference = abs(float(old[field]) - float(r[field]))
            comparisons.append(
                dict(
                    group=group,
                    coordinates=";".join(f"{k}={r[k]:.8g}" for k in keys),
                    quantity=field,
                    reference=old[field],
                    recomputed=r[field],
                    absolute_difference=difference,
                    passed=difference < 1e-6,
                )
            )
    return comparisons


def _continue_aa_step(previous, *, mean=0.925, delta=0.15, k=10.0):
    """Advance the AA solution to a nearby pair of facet potentials or transfer rate.

    Use the neighboring state to initialize the boundary-value problem. At
    each trial current, both catalyst potentials follow from the kinetic laws."""
    old, oldsol, oldJ, oldh, oldo = previous
    params = replace(old.p, k_n=float(k), k_p=float(k))
    model = CooperativeAdaptiveJunction(params, facet_from_mean_delta(mean, delta))
    seed = _map_solution_seed_between_intensities(old, oldsol, model)
    # New surface potentials enter through the boundary residual; this is not
    # a common-mode shift of the physical solution or reuse of saved densities.
    initial = model.solve_state(oldh, oldo, 1.0, previous=seed, tol=8e-7, nmesh=1100)
    if initial.status != 0:
        raise RuntimeError("AA parameter-continuation seed failed: " + initial.message)
    cache = []

    def residual(current):
        """Return the difference between the semiconductor and trial currents in A/m²."""
        h = model.invert_H_for_forward_current(current)
        o = model.invert_O_for_forward_current(current)
        guess = initial if not cache else min(cache, key=lambda z: abs(z[0] - current))[1]
        sol = model.solve_state(h, o, 1.0, previous=guess, tol=3e-7, nmesh=1100)
        if sol.status != 0:
            raise RuntimeError("AA parameter-continuation BVP failed: " + sol.message)
        diag = model.diagnostics(sol, h, o, 1.0)
        cache.append((current, sol, h, o))
        return diag["Jsem_A_m2"] - current

    estimate = max(1e-8, oldJ * model.Jscale / old.Jscale)
    residual(estimate)
    lo, hi = 0.65 * estimate, 1.35 * estimate
    flo, fhi = residual(lo), residual(hi)
    for _ in range(12):
        if flo * fhi <= 0:
            break
        lo *= 0.6
        hi *= 1.5
        flo, fhi = residual(lo), residual(hi)
    if flo * fhi > 0:
        raise RuntimeError("AA parameter-continuation current root not bracketed")
    J = brentq(residual, lo, hi, xtol=2e-9, rtol=2e-10)
    residual(J)
    _, sol, h, o = cache[-1]
    return model, sol, J, h, o


def continue_aa(previous, *, mean=0.925, delta=0.15, k=10.0):
    """Limit each continuation step to 25 mV or half a decade in transfer velocity.

    Only the endpoint enters the parameter sweep."""
    old = previous[0]
    oldmean = (old.facet.band_bending_H_V + old.facet.band_bending_O_V) / 2
    olddelta = old.facet.band_bending_O_V - old.facet.band_bending_H_V
    oldlog = np.log10(old.p.k_n)
    newlog = np.log10(k)
    steps = max(
        1,
        int(np.ceil(abs(mean - oldmean) / 0.025)),
        int(np.ceil(abs(delta - olddelta) / 0.025)),
        int(np.ceil(abs(newlog - oldlog) / 0.5)),
    )
    state = previous
    for a in np.linspace(0, 1, steps + 1)[1:]:
        state = _continue_aa_step(
            state,
            mean=oldmean + a * (mean - oldmean),
            delta=olddelta + a * (delta - olddelta),
            k=10 ** (oldlog + a * (newlog - oldlog)),
        )
    return state


def checked_aa(previous=None, **kwargs):
    """Solve AA and retain the complete state for independent endpoint checks."""
    if previous is None:
        m, ds, dd, il, idi, J, h, o, sol, dg = solve_adaptive_case(**kwargs)
    else:
        m, sol, J, h, o = continue_aa(previous, **kwargs)
    audit = audit_state(m, sol, h, o, bvp_limit=3.1e-7)
    row = state_row(m, sol, h, o, "AA")
    row.update(
        status="ok",
        calculation_origin="recomputed_BVP",
        initialization="fresh_parameter_continuation"
        if previous
        else "dark_and_light_continuation",
        utilization_percent=100 * row["J_OWS_mA_cm2"] / row["J_gen_mA_cm2"],
    )
    return row, audit, (m, sol, J, h, o)


def recompute_sensitivities(data: Path, checks: Path, reference: Path, aa_state):
    """Calculate the AA facet, transfer-velocity and intensity series in Figures S16 and S17."""
    all_audits = []
    comparisons = []
    rows = []
    previous = aa_state
    native_states = [aa_state]
    for mean in [0.70, 0.85, 0.925, 1.00, 1.15]:
        for delta in [0.00, 0.05, 0.10, 0.15, 0.20, 0.30]:
            if delta == 0:
                # Symmetry gives zero net current when both facets have the same bending.
                row = dict(
                    J_OWS_mA_cm2=0.0,
                    status="analytic_symmetry",
                    calculation_origin="symmetry_assignment_no_BVP",
                )
            else:
                previous = min(
                    native_states,
                    key=lambda state: (
                        abs(
                            (state[0].facet.band_bending_H_V + state[0].facet.band_bending_O_V)
                            / 2
                            - mean
                        )
                        + abs(
                            state[0].facet.band_bending_O_V
                            - state[0].facet.band_bending_H_V
                            - delta
                        )
                    ),
                )
                row, audit, previous = checked_aa(previous=previous, mean=mean, delta=delta)
                native_states.append(previous)
                all_audits.append(dict(group="native", mean=mean, delta=delta, **audit))
            row.update(mean_V_bb_0_V=mean, Delta_V_bb_0_V=delta)
            rows.append(row)
            print(
                f"native mean={mean:g} V delta={delta:g} V: J={row['J_OWS_mA_cm2']:.9g}",
                flush=True,
            )
            pd.DataFrame(rows).to_csv(data / "native_band_bending_sweep.csv", index=False)
    gdf = pd.DataFrame(rows)
    comparisons += compare_sweep(
        gdf,
        convert_sweep(pd.read_csv(reference / "native_band_bending_sweep.csv")),
        ["mean_V_bb_0_V", "Delta_V_bb_0_V"],
        "native",
    )
    rows = []
    previous = aa_state
    for k in [0.1, 1.0, 10.0, 100.0, 1000.0]:
        row, audit, previous = checked_aa(previous=previous, k=k)
        row["k_m_s"] = k
        rows.append(row)
        all_audits.append(dict(group="transfer", k_m_s=k, **audit))
        print(f"transfer k={k:g} m/s: J={row['J_OWS_mA_cm2']:.9g}", flush=True)
    kdf = pd.DataFrame(rows)
    kdf.to_csv(data / "common_transfer_rate_sweep.csv", index=False)
    comparisons += compare_sweep(
        kdf,
        convert_sweep(pd.read_csv(reference / "common_transfer_rate_sweep.csv")),
        ["k_m_s"],
        "transfer",
    )
    # Start both intensity branches at the same 10 mW/cm² solution.
    m, sol, J, h, o = aa_state
    states = {10.0: aa_state}
    for points in ([20.0, 30.0], [5.0, 3.0, 1.0]):
        previous = aa_state
        for intensity in points:
            mm, ss, jj, hh, oo, dg = _continue_intensity_from_state(*previous, intensity)
            states[intensity] = (mm, ss, jj, hh, oo)
            previous = states[intensity]
    rows = []
    for intensity in sorted(states):
        mm, ss, jj, hh, oo = states[intensity]
        audit = audit_state(mm, ss, hh, oo, bvp_limit=1.3e-6)
        row = state_row(mm, ss, hh, oo, "AA")
        row.update(
            intensity_mW_cm2=intensity,
            status="ok",
            calculation_origin="recomputed_BVP",
            utilization_percent=100 * row["J_OWS_mA_cm2"] / row["J_gen_mA_cm2"],
        )
        rows.append(row)
        all_audits.append(dict(group="intensity", intensity_mW_cm2=intensity, **audit))
        print(f"intensity={intensity:g} mW/cm^2: J={row['J_OWS_mA_cm2']:.9g}", flush=True)
    idf = pd.DataFrame(rows)
    idf.to_csv(data / "intensity_sweep.csv", index=False)
    comparisons += compare_sweep(
        idf,
        convert_sweep(pd.read_csv(reference / "intensity_sweep.csv")),
        ["intensity_mW_cm2"],
        "intensity",
    )
    comp = pd.DataFrame(comparisons)
    comp.to_csv(checks / "sensitivity_reference_comparison.csv", index=False)
    write_json(checks / "sensitivity_endpoint_checks.json", all_audits)
    if not comp.passed.all():
        raise RuntimeError(
            "Sensitivity regression failed; see sensitivity_reference_comparison.csv"
        )
    return dict(
        native_BVP_states=25,
        native_symmetry_assignments=5,
        transfer_BVP_states=5,
        intensity_states=6,
        maximum_reference_difference=float(comp.absolute_difference.max()),
    )


def run_diagnostics(outdir: Path, reference: Path):
    """Check the intersection of the BB current curve with the HOR/ORR load."""
    outdir.mkdir(parents=True, exist_ok=True)
    m, solver, jv, voc, vocsol, vocdg, op, sol, dg = solve_bb_control()
    audit = audit_state(m, sol, op["U_H_V"], op["U_O_V"], bvp_limit=1.1e-8)
    row = state_row(m, sol, op["U_H_V"], op["U_O_V"], "BB")
    row["state"] = "reverse_HOR_ORR_load_diagnostic"
    row["V_OC_V"] = voc
    pd.DataFrame([row]).to_csv(outdir / "BB_reverse_load.csv", index=False)
    m.energy_profile_dataframe(sol).to_csv(outdir / "BB_reverse_load_profile.csv", index=False)
    # The curve was solved in the BB gauge V_cat,HER=0. These surface
    # energies are explicitly gauge-labelled, unlike the physical profile.
    pd.DataFrame(
        dict(
            Delta_V_cat_V=jv.V_terminal_V,
            J_sem_mA_cm2=jv.Jsem_mA_cm2,
            E_CB_s_HER_gauge_eV=-jv.U_CB_H_V,
            E_CB_s_OER_gauge_eV=-jv.U_CB_O_V,
            BVP_rms_max=jv.BVP_residual,
        )
    ).to_csv(outdir / "BB_semiconductor_JV.csv", index=False)
    ref = float(pd.read_csv(reference / "BB_operating_point.csv").iloc[0]["Jsem_uA_cm2"]) / 1000
    if abs(row["J_sem_mA_cm2"] - ref) > 1e-7:
        raise RuntimeError("BB reverse-load reference comparison failed")
    details = {"BB": dict(V_OC_V=voc, **audit)}
    details["mixed_contact_families"] = {
        "source": "unchanged data/reference/AB_catalyst_off_Voc_sweep.csv and BA_catalyst_off_Voc_sweep.csv",
        "freshly_recomputed": False,
        "used_in_current_SI_figures": False,
        "selection_constraints_for_SI_states_specified": True,
        "note": "These sweeps fix one potential. Table S8 uses the density criterion in Eq. 35.",
    }
    write_json(outdir / "diagnostic_summary.json", details)
    return details


def solve_open_circuit(mode: str, cutoff: float = 0.1):
    """Solve for the two catalyst potentials under illumination at zero Faradaic current.

    For AA, AB and BA, enforce J_sem=0 and max(n/N_C,p/N_V)=cutoff (SI Eq. 35).
    For BB, find the zero of J_sem and set the mean potential to zero.
    Return the state table row, residual checks and an RHE-referenced profile.
    The density limit selects an upper-bound state for the three adaptive cases."""
    if mode not in ("AA", "AB", "BA", "BB") or not 0 < cutoff < 1:
        raise ValueError("Expected AA, AB, BA or BB and a cutoff between 0 and 1")
    m = CooperativeAdaptiveJunction(
        ModelParams(),
        FacetConfig(),
        lambda_H=float(mode[0] == "B"),
        lambda_O=float(mode[1] == "B"),
    )
    if mode == "BB":
        # The load-line solver uses V_HER=0. Translate its zero-current
        # solution to mean potential zero before the final refinement.
        dv, seed, _ = BBLoadLineSolver(m).solve_voc()
        h, o = -dv / 2, dv / 2
        previous = _gauge_shift_seed(m, seed, h)
    else:
        # Estimates from the contact Boltzmann populations at the cutoff
        # and the difference between the native facet band bendings.
        gap = m.Phi_O_Sch_eV - m.Phi_H_Sch_eV
        offset = -m.VT * np.log(cutoff)
        e_limit = offset - m.Phi_H_Sch_eV
        p_limit = m.p.Eg - m.Phi_O_Sch_eV - offset
        initial = {
            "AA": (-m.facet.band_bending_H_V + gap, p_limit),
            "AB": (e_limit, -gap),
            "BA": (-gap, p_limit),
        }[mode]
        previous = None

        def residual(pair):
            """Scale the current and peak density so both residuals are dimensionless."""
            nonlocal previous
            previous = m.solve_state(*pair, 1.0, previous=previous, nmesh=500, tol=1e-7)
            if not previous.success:
                raise RuntimeError(f"{mode}: {previous.message}")
            _, n, p, _, _, _, _, jn, jp, *_ = m.profiles(previous, 2401)
            ratio = max(n.max() / m.Nc, p.max() / m.Nv)
            return [(jn[0] + jp[0]) / m.Jscale, np.log(ratio / cutoff)]

        result = root(residual, initial, tol=1e-10)
        if not result.success or np.linalg.norm(result.fun, np.inf) > 1e-8:
            raise RuntimeError(f"{mode}: {result.message} (residuals {result.fun})")
        h, o = map(float, result.x)

    sol = m.solve_state(h, o, 1.0, previous=previous, nmesh=850, tol=1e-8)
    audit = audit_state(
        m, sol, h, o, faradaic_active=False, bvp_limit=1.1e-8, balance_limit_A_m2=1e-8
    )
    # Independently check the refined state on a denser grid, including
    # both interfaces. The limiting species and its position are outputs.
    x, n, p, *_ = m.profiles(sol, 7201)
    ratios = np.array([n / m.Nc, p / m.Nv])
    carrier, location = np.unravel_index(ratios.argmax(), ratios.shape)
    peak = float(ratios[carrier, location])
    if mode == "BB":
        error, rule = h + o, "zero mean potential"
        if abs(o - h - m.Phi_difference_Sch_eV) > 1e-8:
            raise RuntimeError("BB zero-current voltage differs from the barrier difference")
    else:
        error, rule = peak - cutoff, "maximum carrier density ratio"
    if not np.isfinite(error) or abs(error) > 1e-8:
        raise RuntimeError(f"{mode}: {rule} residual {error}")
    audit.update(
        selection_rule=rule,
        selection_residual=error,
        density_cutoff=None if mode == "BB" else cutoff,
        peak_density_ratio=peak,
        peak_carrier=("n", "p")[carrier],
        peak_x_over_L=float(x[location]),
    )
    row = state_row(m, sol, h, o, mode, faradaic_active=False)
    row.update(
        selected_Delta_V_cat_V=o - h,
        numerical_state_recomputed=True,
        selection_rule_specified=True,
        provenance="recomputed_BVP",
        selection_rule=rule,
        peak_density_ratio=peak,
    )
    return row, audit, m.energy_profile_dataframe(sol, npts=7201)


def open_circuit_states(data: Path, checks: Path):
    """Save all four independently solved open-circuit states and profiles."""
    rows, audits = [], {}
    for mode in ("AA", "AB", "BA", "BB"):
        print(f"Solving illuminated {mode} at open circuit", flush=True)
        row, audits[mode], profile = solve_open_circuit(mode)
        rows.append(row)
        profile.to_csv(data / f"{mode}_open_circuit_profile.csv", index=False)
    pd.DataFrame(rows).to_csv(data / "selected_catalyst_off_states.csv", index=False)
    write_json(checks / "open_circuit_checks.json", audits)


def reproduce(
    outdir: Path,
    full_sweeps: bool = False,
    reference_dir: Path | None = None,
    diagnostics: bool = False,
    plots: bool = True,
    allow_existing: bool = False,
):
    """Write numerical tables, convergence checks, figures and run metadata to outdir.

    Both modes recompute Figure 2 and Table S8. The reference directory holds
    the comparison profiles and sweep data. Use a new folder for each study."""
    outdir = Path(outdir).resolve()
    if outdir.exists() and any(outdir.iterdir()) and not allow_existing:
        raise FileExistsError(
            f"Output directory is not empty: {outdir}. Choose a new directory or --overwrite."
        )
    outdir.mkdir(parents=True, exist_ok=True)
    reference = Path(reference_dir).resolve() if reference_dir else REFERENCE
    if (
        not (reference / "AA_operating_profile.csv").exists()
        and (reference / "reference").is_dir()
    ):
        reference = reference / "reference"
    data = outdir / "data"
    checks = outdir / "validation"
    data.mkdir(exist_ok=True)
    checks.mkdir(exist_ok=True)
    start = time.monotonic()
    metadata = dict(
        python=sys.version,
        platform=platform.platform(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        pandas=pd.__version__,
        full_sweeps=full_sweeps,
        reference_directory=(
            str(reference.relative_to(ROOT)) if reference.is_relative_to(ROOT) else str(reference)
        ),
        started_at_UTC=datetime.now(timezone.utc).isoformat(),
        physical_inputs={
            "semiconductor": asdict(ModelParams()),
            "facets": asdict(FacetConfig()),
            "Faradaic": asdict(FaradaicConfig()),
        },
        groups={},
    )
    write_json(outdir / "run_metadata.json", metadata)
    print("Solving AA and BA finite-current endpoints", flush=True)
    aa_row, aa_audit, aa_state = checked_aa()
    aa, aasol, Jaa, haa, oaa = aa_state
    ba, Jba, hba, oba, basol, badg, bachk = solve_ba_finite_current()
    ba_audit = audit_state(ba, basol, hba, oba, bvp_limit=1.1e-8, balance_limit_A_m2=1e-8)
    ba_row = state_row(ba, basol, hba, oba, "BA")
    ba_row.update(status="ok", calculation_origin="recomputed_BVP")
    rows = [aa_row, ba_row]
    pd.DataFrame(rows).to_csv(data / "operating_states.csv", index=False)
    for mode, m, sol in [("AA", aa, aasol), ("BA", ba, basol)]:
        m.energy_profile_dataframe(sol).to_csv(
            data / f"{mode}_operating_profile.csv", index=False
        )
    metadata["groups"]["operating"] = "AA and BA transport and kinetic balance"
    checks_baseline = {
        "AA": aa_audit,
        "BA": ba_audit,
        "BA_two_potential_root_success": bool(bachk.success),
        "BA_two_potential_root_residual_A_m2": bachk.fun.tolist(),
    }
    # A common 0-V catalyst potential is an explicit state definition in the SI.
    dark = []
    for mode in ["AA", "AB", "BA", "BB"]:
        m = CooperativeAdaptiveJunction(
            ModelParams(),
            FacetConfig(),
            lambda_H=float(mode[0] == "B"),
            lambda_O=float(mode[1] == "B"),
        )
        sol = m.solve_dark_equilibrium()
        audit = audit_state(m, sol, 0.0, 0.0, 0.0, faradaic_active=False, bvp_limit=1.1e-8)
        row = state_row(m, sol, 0.0, 0.0, mode, light_fraction=0, faradaic_active=False)
        row["calculation_origin"] = "recomputed_common_Fermi_dark_BVP"
        dark.append(row)
        m.energy_profile_dataframe(sol).to_csv(
            data / f"{mode}_dark_equilibrium_profile.csv", index=False
        )
        checks_baseline[f"{mode}_dark"] = audit
    pd.DataFrame(dark).to_csv(data / "dark_equilibrium_states.csv", index=False)
    # Explicit regression of the BA distinction: fixed barrier, reduced
    # local bending, and almost eliminated left-right surface difference.
    bd = next(r for r in dark if r["architecture"] == "BA")
    ba_physics = dict(
        Phi_B_HER_eV=ba_row["Phi_B_HER_eV"],
        dark_V_bb_HER_V=bd["V_bb_HER_V"],
        operating_V_bb_HER_V=ba_row["V_bb_HER_V"],
        surface_band_shift_eV=ba_row["E_CB_s_HER_eV"] - bd["E_CB_s_HER_eV"],
        bulk_band_shift_eV=ba_row["E_CB_bulk_eV"] - bd["E_CB_bulk_eV"],
        surface_energy_difference_eV=ba_row["Delta_E_CB_surface_eV"],
    )
    # These checks also run under python -O. They compare solved values
    # with the baseline after the kinetic and transport solves finish.
    for field, expected, limit in [
        ("Phi_B_HER_eV", 0.9552120108495786, 1e-10),
        ("operating_V_bb_HER_V", 0.308893959609, 1e-7),
        ("surface_energy_difference_eV", 0.0016669487594, 1e-8),
    ]:
        if not np.isclose(ba_physics[field], expected, rtol=0, atol=limit):
            raise RuntimeError(f"BA {field}: expected {expected}, got {ba_physics[field]}")
    if not ba_physics["operating_V_bb_HER_V"] < ba_physics["dark_V_bb_HER_V"]:
        raise RuntimeError("BA band bending at Pt did not decrease from its dark value.")
    checks_baseline["BA_physical_definitions"] = ba_physics
    comparisons = []
    for mode in ["AA", "BA"]:
        expected = convert_profile(pd.read_csv(reference / f"{mode}_operating_profile.csv"))
        current = pd.read_csv(data / f"{mode}_operating_profile.csv")
        for field in expected:
            # Densities span many orders of magnitude, so their comparison
            # is relative. Energies/currents use absolute SI-reported units.
            delta = np.abs(current[field].to_numpy() - expected[field].to_numpy())
            if field in ("n_cm3", "p_cm3"):
                metric = float(np.max(delta / np.maximum(np.abs(expected[field]), 1e-300)))
                limit = 1e-5
                kind = "relative"
            else:
                metric = float(np.max(delta))
                limit = 1e-6
                kind = "absolute"
            comparisons.append(
                dict(
                    architecture=mode,
                    quantity=field,
                    comparison=kind,
                    maximum_difference=metric,
                    tolerance=limit,
                    passed=metric <= limit,
                )
            )
    comp = pd.DataFrame(comparisons)
    comp.to_csv(checks / "baseline_reference_comparison.csv", index=False)
    if not comp.passed.all():
        raise RuntimeError("Baseline profile regression failed")
    write_json(checks / "baseline_endpoint_checks.json", checks_baseline)
    metadata["groups"]["dark"] = "four dark equilibria at a common Fermi level"
    open_circuit_states(data, checks)
    metadata["groups"]["selected_catalyst_off"] = (
        "illuminated open circuit with Eq. 35 for AA, AB and BA and zero mean potential for BB"
    )
    if full_sweeps:
        summary = recompute_sensitivities(data, checks, reference, aa_state)
        metadata["groups"]["sensitivities"] = dict(origin="solved by continuation", **summary)
        thickness, summary = run_thickness(outdir / "thickness", reference_dir=reference)
        thickness.to_csv(data / "AA_thickness_sweep.csv", index=False)
        thickness[thickness.source == "full"].to_csv(
            data / "AA_thickness_plot_data.csv", index=False
        )
        metadata["groups"]["thickness"] = dict(origin="solved by continuation", **summary)
    else:
        export_reference_tables(data, reference)
        metadata["groups"]["sensitivities"] = "imported stored tables; no sensitivity BVP rerun"
        metadata["groups"]["thickness"] = "imported stored 62-point table; no thickness BVP rerun"
    if diagnostics:
        run_diagnostics(outdir / "diagnostics", reference)
        metadata["groups"]["additional_diagnostics"] = "BB reverse load"
    if plots:
        from plot_publication import make_figures, plot_figure2a, plot_figure2b

        make_figures(data, outdir / "figures")
        plot_figure2a(data, outdir / "figures")
        plot_figure2b(data, outdir / "figures")
        metadata["groups"]["figures"] = (
            "Figures 2a, 2b and S15-S18 rendered from this run. S14 is a separate schematic."
        )
    metadata["elapsed_seconds"] = time.monotonic() - start
    metadata["passed"] = True
    write_json(outdir / "run_metadata.json", metadata)
    print(f"Completed in {metadata['elapsed_seconds']:.1f} s: {outdir}", flush=True)
    return metadata


def main():
    """Read paths and study options, then run the requested calculations."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--outdir",
        type=Path,
        default=ROOT / "reproduced_output/full",
        help="Output folder (default: reproduced_output/full)",
    )
    ap.add_argument(
        "--full-sweeps", action="store_true", help="Recompute the parameter and thickness sweeps"
    )
    ap.add_argument(
        "--precomputed-dir",
        type=Path,
        default=None,
        help="Reference CSV directory; used only for comparisons with --full-sweeps",
    )
    ap.add_argument(
        "--diagnostics",
        action="store_true",
        help="Calculate the BB reverse current with both product gases present",
    )
    ap.add_argument(
        "--no-plots", action="store_true", help="Write only numerical results and checks"
    )
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow writing into the specified existing output directory; does not delete it",
    )
    args = ap.parse_args()
    reproduce(
        args.outdir,
        args.full_sweeps,
        args.precomputed_dir,
        args.diagnostics,
        not args.no_plots,
        args.overwrite,
    )


if __name__ == "__main__":
    main()
