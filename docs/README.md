# Running individual studies

Run the commands from the repository root after [installing the dependencies](../README.md#run-the-model). On Windows, use `.\.venv\Scripts\python.exe` in place of `python` if the environment is inactive.

## Where to start in the code

| Calculation | Source | Main inputs or outputs |
|---|---|---|
| Absorption and transport | [CooperativeAdaptiveJunction](../code/cooperative_adaptive_junction_simulator.py) | `ModelParams`, `FacetConfig` and `FaradaicConfig`. The class name is retained for existing Python imports. |
| Contact boundary conditions | `surface_band_potentials` and `_bc` in the same module | Pt at x = 0 and CoOₓ at x = L. `lambda_H` and `lambda_O` select A (0) or B (1). |
| Open circuit | [solve_open_circuit](../code/reproduce.py) | Architecture, carrier-density cutoff and the two catalyst potentials |
| Operating points | `solve_ows` and `solve_ba_finite_current` in the transport module | Current balance with both Faradaic reactions |
| Profile and current columns | [publication_data.py](../code/publication_data.py) | Conversion to eV, V vs RHE, µm and mA cm⁻² |
| Numerical checks | [audit_state](../code/validation_checks.py) | Charge conservation, boundary signs, band gap and carrier statistics |
| Figure and table checks | [check_figure2a.py](../code/check_figure2a.py) | Both panels of [Figure 2](../verification/Figure_2.pdf) and [Table S8](../verification/Table_S8.tex) |

[Model inputs](NOTATION.md) · [Equations and solver settings](NUMERICAL_METHODS.md) · [CSV column definitions](OUTPUT_SCHEMA.csv)

## Change a parameter

For example, calculate the AA operating point for a 0.20 V difference in native band bending while holding the mean at 0.925 V. Run this in Python from the repository root.

```python
import sys
sys.path.insert(0, "code")
from reproduce import checked_aa

row, checks, state = checked_aa(mean=0.925, delta=0.20, k=10.0, intensity=10.0)
print("Current density (mA/cm²)", row["J_OWS_mA_cm2"])
print("Catalyst potential separation (V)", row["Delta_V_cat_V"])
print("Current balance residual (A/m²)", checks["integrated_current_balance_A_m2"])
```

`k` is the common electron and hole transfer velocity in m/s. Intensity is in mW/cm². The two native bendings are `mean - delta/2` at Pt and `mean + delta/2` at CoOₓ. For the example above the current density is approximately 0.9564 mA/cm².

## Parameter grids

| SI figure | Study | Grid |
|---|---|---|
| S14 | Transport and contact schematic | [TikZ source](Figure_S14_model_framework.tex) |
| S15 | AA and BA operating states | 1 µm absorber at 10 mW/cm² |
| S16 | Native band bending | Five mean values and six asymmetries. Symmetry gives zero current at zero asymmetry. The other 25 cases are numerical solutions. |
| S17 | Transfer velocity | 0.1, 1, 10, 100 and 1000 m/s |
| S17 | Intensity at 365 nm | 1, 3, 5, 10, 20 and 30 mW/cm² |
| S18 | Absorber thickness | 31 points from 0.01 to 10 µm. The additional 31 points from 0.05 to 0.5 µm resolve the thin-absorber regime. |

### Transport and thickness

```sh
python code/reproduce.py --full-sweeps --diagnostics --outdir reproduced_output/study
python code/check_figure2a.py --outdir reproduced_output/study
python code/AA_thickness_sweep.py --lengths-um 0.1 1 4 10 --outdir reproduced_output/selected
```

Omit `--lengths-um` and its values to calculate both thickness grids. Use `--no-plots` with `reproduce.py` for tables and validation files only.

### Reverse reactions and convergence

```sh
python code/BB_schottky_loadline_solver.py --outdir reproduced_output/BB_loadline
python code/BB_profile_validation.py --outdir reproduced_output/BB_profiles
python code/validate_convergence.py --outdir reproduced_output/convergence
python -m unittest discover -s tests -v
```

The BB scripts calculate the intersection of the semiconductor and reverse-reaction current curves and check that a common potential shift leaves the semiconductor current unchanged. The convergence test refines the AA and BA solutions at fixed catalyst potentials and checks the integrated recombination rate on two grids.

### Redraw stored data

```sh
python code/plot_publication.py --data-dir data/publication --outdir redrawn_figures
python code/AA_thickness_crossover_report.py --outdir redrawn_figures/thickness
python code/build_framework.py --outdir redrawn_figures
```

Only the last command requires pdfLaTeX, standalone, TikZ and Latin Modern. The numerical calculations use Python alone. The [figure index](../FIGURE_INDEX.csv) maps the original filenames in `figures/` to the final SI numbering. The older `NatureCatalysis_SI_energy_voltage_BA_clarified.tex` and `Figure_S15_model_framework.tex` are archived sources from the previous submission.

### Check a download

Run `python code/verify_package.py` before adding local files. The manifest lists the size and SHA-256 digest of each distributed file. For a Git checkout on Windows, `python code/verify_package.py --git-eol` also checks text files after reversing Git’s conversion from LF to CRLF. Standard output directories, `.venv` and Python caches are excluded.
