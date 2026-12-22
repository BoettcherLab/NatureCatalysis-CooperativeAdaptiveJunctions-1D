# Coupled adaptive junctions in SrTiO₃

**Coupled Adaptive Junctions Govern Overall Photoelectrochemical Water Splitting**  
Aaron J. Kaufman, Kaden Wheeler, Martha Kubakh, Ethan J. Crumlin and Shannon W. Boettcher

This one-dimensional model calculates carrier transport through an illuminated *n*-SrTiO₃ absorber with Pt and CoOₓ contacts. The native difference in band bending biases initial charge collection. The two contacts share the absorber, so their operating potentials and the current must satisfy the semiconductor transport equations and both catalyst charge balances.

[Figure 2](verification/Figure_2.pdf) · [Table S8](verification/Table_S8.tex) · [Equations and numerical methods](docs/NUMERICAL_METHODS.md) · [Parameters and units](docs/NOTATION.md) · [Data columns](docs/OUTPUT_SCHEMA.csv)

## Results at 365 nm and 10 mW cm⁻²

The first letter identifies Pt, the hydrogen evolution contact. The second identifies CoOₓ, the oxygen evolution contact. At an adaptive junction (A), the surface band energy stays fixed as the catalyst polarizes. At a buried junction (B), the barrier height stays fixed and the surface bands shift with the catalyst electron energy.

| Contacts | Open-circuit voltage (V) | Operating separation (V) | Forward current (mA cm⁻²) |
|---|---:|---:|---:|
| AA | 2.717 | 1.885586 | 0.945386 |
| AB | 0.696 | — | — |
| BA | 2.170 | 1.676636 | 0.030379 |
| BB | 0.150 | — | — |

The absorber is 1 µm thick. AB and BB fall below the 1.229 V reversible water-splitting voltage. AA and BA both exceed this voltage. Their operating currents differ by a factor of 31 because the BA surface band energies nearly coincide during operation, increasing contact recombination.

![Calculated dark and illuminated band profiles for AA, AB, BA and BB](figures/Figure_2a.png)

**Figure 2a.** Each panel sets the Pt electron energy to zero. The [profile files](data/publication/) use the electron energy of the reversible hydrogen electrode (RHE) as zero. For each illuminated panel the plotting code adds the numerical Pt potential in volts to the energies in eV.

## Run the model

Download and extract the repository, or clone it with Git. Open a terminal in the directory containing `README.md`. The commands below use Python 3.12 and the [tested package versions](code/requirements-tested.txt).

**Windows PowerShell**

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r code\requirements-tested.txt
.\.venv\Scripts\python.exe code\reproduce.py --outdir reproduced_output\baseline
.\.venv\Scripts\python.exe code\check_figure2a.py --outdir reproduced_output\baseline
```

**macOS or Linux**

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r code/requirements-tested.txt
python code/reproduce.py --outdir reproduced_output/baseline
python code/check_figure2a.py --outdir reproduced_output/baseline
```

The baseline run solves the four dark states, the four open-circuit states and the AA and BA operating points. It draws the sensitivity and thickness panels from the stored parameter sweeps. Use a different `--outdir` to keep a second run alongside the first.

The checker compares the results with the submitted vector artwork and table. A passing run reports `"all_passed": true`. It checks 36 table entries, 20 band and Fermi-level profiles, 18 energy levels and the six current–voltage points. The [comparison tables](validation/figure_2/) give the errors for individual quantities.

| Location under `reproduced_output/baseline/` | What to look for |
|---|---|
| `data/selected_catalyst_off_states.csv` | Both catalyst potentials vs RHE and the open-circuit photovoltage |
| `data/*_open_circuit_profile.csv` | Band energies, quasi-Fermi levels, carrier densities and currents at 7,201 positions per device |
| `data/operating_states.csv` | Current, voltage, contact recombination and bulk recombination in AA and BA |
| `figures/` | Figures 2a, 2b and S15–S18 in PDF and PNG format |
| `validation/open_circuit_checks.json` | Limiting carrier, position, density and residual charge imbalance |
| `validation/figure_2a_table_S8.json` | Comparison totals and maximum profile errors |
| `run_metadata.json` | Parameters, software versions and origin of each set of results |

## How the potentials are determined

**Dark equilibrium.** Both contacts are at 0 V vs RHE. Generation and Faradaic currents vanish, and a common Fermi level spans the absorber.

**Illuminated open circuit.** Setting both Faradaic currents to zero gives an upper-limit estimate of the photovoltage. Electrons and holes can still transfer in both directions across each semiconductor–catalyst interface. Their conventional currents cancel. For AA, AB and BA the two equations for the catalyst potentials are given by SI Eq. 35.

$$J_{\rm sem}=J_n+J_p=0,\qquad
\max_{0\le x\le L}\left\{\frac{n(x)}{N_C},\frac{p(x)}{N_V}\right\}=0.1.$$

For BB, only the difference between the two potentials affects the current. The calculation finds its zero and sets the mean potential to zero. In every case the photovoltage is the CoOₓ potential minus the Pt potential. [The solver](code/reproduce.py) calculates both potentials before [the checker](code/check_figure2a.py) reads Figure 2 and Table S8.

**Water splitting.** With the HER and OER kinetics included, the two catalyst charge balances set the operating current and potential separation. The [operating profiles](data/publication/) give the local concentrations and quasi-Fermi levels. The BB calculation with both product gases present treats hydrogen oxidation and oxygen reduction as a separate reverse-current case.

## Recalculate every sweep

Use the same environment as the baseline run. The full study includes the facet, transfer-velocity, intensity and thickness sweeps, the BB reverse-load calculation, mesh refinement and the regression tests. Allow several minutes.

| Platform | Command |
|---|---|
| Windows PowerShell | `.\.venv\Scripts\python.exe code\run_all.py` |
| macOS or Linux with the environment activated | `python code/run_all.py` |

Results go to `reproduced_output/full_suite/`. Pass `--outdir reproduced_output/run2` for another run. The original shell and PowerShell launchers call this same driver.

[Running individual studies](docs/README.md) · [Figure index](FIGURE_INDEX.csv) · [Validation results](validation/README.md) · [Original calculations](provenance/README.md)

## Citation and license

Please cite the manuscript above when using this model. [Citation metadata](CITATION.cff) and the [MIT license](LICENSE) are included.
