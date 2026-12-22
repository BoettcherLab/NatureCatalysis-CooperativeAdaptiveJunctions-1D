# Numerical data

The [column definitions](../../docs/OUTPUT_SCHEMA.csv) list the units and source files for each quantity. Coordinates run from Pt at zero to CoOₓ at the absorber thickness.

| Files | Conditions | Use |
|---|---|---|
| `dark_equilibrium_states.csv` and `*_dark_equilibrium_profile.csv` | Both catalysts at 0 V vs RHE in the dark | Figure 2a reference |
| `selected_catalyst_off_states.csv` and `*_open_circuit_profile.csv` | 365 nm illumination, zero Faradaic current and reversible interfacial carrier transfer | Figure 2 and Table S8 |
| `operating_states.csv` and `*_operating_profile.csv` | AA and BA with HER and OER kinetics | Figures 2b and S15 and Table S8 |
| `native_band_bending_sweep.csv` | Five mean bendings, each with six asymmetries | Figure S16 |
| `common_transfer_rate_sweep.csv` and `intensity_sweep.csv` | Equal electron and hole transfer velocities or varying light intensity | Figure S17 |
| `AA_thickness_plot_data.csv` | 31 global thickness points | Figure S18 |
| `AA_thickness_sweep.csv` | Global grid and 31 additional thickness points | Thickness analysis |

The five symmetric cases have zero current by symmetry. The label `symmetry_assignment_no_BVP` distinguishes them from the 25 calculated asymmetric cases. An empty forward-current cell indicates a state outside forward water splitting. See [the current conventions](../../docs/NOTATION.md) for the individual carrier and catalyst signs.
