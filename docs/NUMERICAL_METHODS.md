# Numerical methods and equation-to-code guide

The equations below follow the transport, carrier-transfer and catalyst balance sections of the Supplementary Information (SI). Each section identifies the corresponding Python routine. The [parameter table](NOTATION.md) gives the inputs in the units used by the code.

## 1. Physical problem and boundary data

The semiconductor occupies 0≤x≤L. It contains uniformly ionized donors, nondegenerate carriers and spatially uniform generation. The SI equations are

$$n=N_Ce^{-(E_{\rm CB}-E_{F,n})/(k_BT)},\qquad
p=N_Ve^{-(E_{F,p}-E_{\rm VB})/(k_BT)},$$

$$E_{\rm CB}''=\frac{q^2}{\epsilon}(p-n+N_D),\quad
J_n=\mu_n nE_{F,n}',\quad J_p=\mu_p pE_{F,p}',$$

$$J_n'=q(R-G),\qquad J_p'=q(G-R),$$

$$R=\frac{np-n_i^2}{\tau_p(n+n_i)+\tau_n(p+n_i)}.$$

Here E is in joules in the dimensional equations, epsilon=epsilon_0 epsilon_r, and primes denote x derivatives. See SI `eq:poisson`, `eq:dd`, `eq:continuity`, `eq:srh`. The code uses the algebraically equivalent coordinate U=−E/q. The band energy and the quasi-Fermi energy are distinct state information; they are not equated under illumination.

Generation is G=I_0(1−exp(−alpha L))/[(hc/wavelength)L]. The Beer–Lambert factor determines the total number of generated pairs. It does not introduce a spatial generation gradient. For thickness or intensity changes, the normalization is recalculated for the new parameters.

At an A contact E_CB,s is pinned. At a B contact E_CB,s=E_cat+Phi_B^0. `surface_band_potentials()` returns those conditions on the internal U coordinate. `lambda_i` selects the two limiting boundary conditions.

## 2. Nondimensionalization and the six state variables

Define

$$s=x/L,\quad V_T=k_BT/q,\quad \mu_* = \min(\mu_n,\mu_p),$$

$$n_* = \frac{G_{\rm ref}L^2}{\mu_* V_T},\qquad J_* = qG_{\rm ref}L,$$

$$N=n/n_*,\quad P=p/n_*,\quad j_n=J_n/J_*,\quad j_p=J_p/J_*.$$

`Gref` is the uniform generation rate at the selected incident intensity. The continuation parameter `light_fraction` multiplies this rate while the density and current scales remain fixed. The arrays `jn` and `jp` denote scaled conventional currents along +x.

The six components in `y` are

$$y=(v,d,\ell_n,\ell_p,j_n,j_p),\quad
v=(U_{\rm CB}-U_{\rm CB}^{\rm ref})/V_T,\quad
d=-dv/ds,\quad \ell_n=\ln N,\quad\ell_p=\ln P.$$

Log densities maintain positive carrier populations. Define

$$A=\frac{q n_*L^2}{\epsilon V_T},\quad m_n=\mu_n/\mu_*,\quad m_p=\mu_p/\mu_*,\quad
D=N_D/n_*,\quad r=R/G_{\rm ref}.$$

`_ode(light_fraction)` evaluates, in this order,

$$\frac{dv}{ds}=-d,\qquad \frac{dd}{ds}=A(P-N+D),$$

$$\frac{d\ell_n}{ds}=\frac{j_n}{m_nN}-d,\qquad
\frac{d\ell_p}{ds}=-\frac{j_p}{m_pP}+d,$$

$$\frac{dj_n}{ds}=r-f,\qquad \frac{dj_p}{ds}=f-r,$$

where $f$ is `light_fraction`. The last two equations give spatial constancy of total current. The variables called `mob_n`, `mob_p`, `Apois`, `ND_scaled` and `nscale` store these coefficients.

## 3. The six boundary residuals

Two residuals set v at the two surfaces. Four implement reversible carrier transfer. With kappa_n=k_n L/(mu_* V_T) and similarly for holes,

$$j_n(0)=\kappa_n(N_H-N_{{\rm eq},H}),\qquad
j_p(0)=-\kappa_p(P_H-P_{{\rm eq},H}),$$

$$j_n(1)=-\kappa_n(N_O-N_{{\rm eq},O}),\qquad
j_p(1)=\kappa_p(P_O-P_{{\rm eq},O}).$$

`_bc()` subtracts each right-hand side from the corresponding conventional current. The signs follow from the outward normal at each contact and the carrier charge.

The equilibrium populations are set by each catalyst energy:

$$n_{{\rm eq},i}=N_Ce^{-(E_{{\rm CB},s,i}-E_{{\rm cat},i})/(k_BT)},\quad
p_{{\rm eq},i}=N_Ve^{-(E_{{\rm cat},i}-E_{{\rm VB},s,i})/(k_BT)}.$$

The code evaluates N_eq=(n_i/n_*) exp(v−r_i) and P_eq=(n_i/n_*) exp(r_i−v), where r_i=(V_cat,i−U_0)/V_T and U_0=U_CB^ref+V_T ln(N_C/n_i). The n_i prefactor and U_0 offset cancel to give the physical Boltzmann factors above. 

## 4. Collocation, initial mesh and residual tolerances

`scipy.integrate.solve_bvp` uses fourth-order collocation and a damped Newton iteration with a Jacobian estimated by forward differences. The initial mesh clusters points at the two contacts.

$$s_j=\tfrac12[1-\cos(\pi j/(M-1))],$$

The number of initial points is M. Adaptive refinement can increase the mesh to 180,000 nodes.

SciPy controls the interval RMS residual of the normalized ODE defect (y′−f)/(1+|f|). The same dimensionless tolerance bounds the absolute boundary residuals. The validation files report status, maximum interval residual, mesh size and iteration count. Mesh refinement provides a separate estimate of the changes in the physical outputs.

The main calculations use the following settings.

| Calculation | Initial nodes | Requested ODE tolerance |
|---|---:|---:|
| General dark / illuminated defaults | 800 | 2e-7 / 6e-7 |
| Final AA operating point | 1100 | 3e-7 |
| Final BA operating point | 1800 | 1e-8 |
| Reported common-Fermi dark references | 1800 | 1e-8 |
| Thickness continuation endpoints | 1100 | 3e-7 |
| Intensity continuation endpoints | 900 | 1.2e-6 |
| BB absolute-reference validation | 1800 | 1e-8 |
| AA, AB and BA open-circuit trials | 500 | 1e-7 |
| Final open-circuit profiles for all four architectures | 850 | 1e-8 |

The output tables sample the collocation spline at 1,801 points for dark and finite-current profiles and 7,201 points for illuminated open circuit. Most current integrals use a 2,401-point grid.

## 5. Initial guesses and continuation

`equilibrium_seed()` first solves Poisson’s equation at a common catalyst potential and calculates the equilibrium carrier densities. For distinct catalyst potentials, `solve_state()` increases their separation in increments of approximately 0.06 V in the dark. If a direct illuminated solve fails, the code approaches the requested light fraction in eleven logarithmic steps starting at 10⁻⁴. When these steps use a looser tolerance, the final solution is refined at the requested tolerance.

`_high_injection_seed()` estimates the excess carrier density from twice the generation rate times the shorter carrier lifetime. `_Seed` interpolates the resulting initial profile onto the next mesh.

Each sensitivity sweep uses the last converged solution as an initial guess. Intermediate steps limit changes in mean or differential band bending to 25 mV and changes in the transfer velocity to half a decade. The tables report the requested grid points.

The intensity sweep starts at 10 mW/cm². One branch proceeds to 20 and 30 mW/cm², the other to 5, 3 and 1 mW/cm². The thickness sweep proceeds in order of increasing thickness. As the generation rate and thickness change, the code rescales the log densities and currents to preserve their dimensional values in the initial guess.

To avoid overflow during Newton iterations, the solver limits natural exponents for carrier densities to [−220, 120] and base-10 kinetic exponents to [−120, 120]. The endpoint checks reject states that reach a carrier-density or transfer exponent limit.

## 6. Forward OWS: current as the outer unknown

For a positive trial current J, invert the two reversible catalyst laws with `brentq`:

$$j_H(V_H)=-J,\qquad j_O(V_O)=J.$$

Those potentials determine the boundary data for the semiconductor BVP. Compute its total current J_sem and solve the scalar residual

$$F(J)=J_{\rm sem}(V_H(J),V_O(J))-J=0.$$

AA uses `xtol=2e-9` A/m² and `rtol=2e-10` for the current root. BA uses `xtol=rtol=2e-11`. Both calculations refine the semiconductor profiles at the resulting potentials and verify the catalyst current balances.

For BA, the routine also solves both catalyst balances simultaneously with `scipy.optimize.root`. This checks the scalar current formulation using the same spatial model.

`faradaic_currents_A_m2` evaluates the reversible rate expressions in the SI, including the transport limits for the reverse reactions. It converts A/cm² to A/m² before comparing with the semiconductor current.

## 7. Dark, catalyst-off and reverse-load states

`solve_dark_equilibrium()` sets both catalyst potentials to 0 V with generation and Faradaic currents set to zero. The Fermi level is uniform, and both carrier currents vanish. The operating-point solver uses a separate initial guess, `solve_relaxed_dark()`, at the two redox potentials.

At full illumination, setting both Faradaic currents to zero gives one independent condition, J_sem = J_n + J_p = 0. Transfer in both directions at each semiconductor–catalyst interface remains in the boundary conditions. The electron and hole currents can be nonzero and cancel.

For AA, AB and BA, `solve_open_circuit` evaluates SI Eq. 35 at each trial pair of catalyst potentials. Let

$$r=\max_{0\le x\le L}\left\{\frac{n(x)}{N_C},\frac{p(x)}{N_V}\right\}.$$

The two dimensionless residuals supplied to `scipy.optimize.root` are $J_{\rm sem}/J_*$ and $\ln(r/0.1)$. Each evaluation solves the illuminated boundary-value problem and samples 2,401 points including both interfaces. Initial estimates use the dark barrier heights, the native band bending and $V_T\ln(10)$. For AA and BA the maximum occurs at the CoOₓ surface and involves holes. For AB it occurs at Pt and involves electrons.

For BB, both barriers are fixed. A scalar Brent solve finds the zero of the semiconductor current as a function of potential separation. Shifting both catalyst potentials to give a mean of zero fixes the energy reference.

For all four architectures the final refinement uses a collocation tolerance of 1e-8. The run checks both charge balances to 1e-8 A/m², the selection residual to 1e-8 and the carrier profiles on a 7,201-point grid. The Pt-referenced plot uses E_plot/eV = E_RHE-referenced/eV + V_HER/V. The verification script reads the SI and vector figure separately after the numerical run.

With both product gases present, the reverse current has magnitude $I>0$, with $j_H=I$ and $j_O=-I$. The intersection satisfies $J_{\rm BB}(\Delta V_{\rm load}(I))+I=0$. The code uses $z=-\log_{10}(1-I/I_{\rm lim})$ to resolve currents near the gas transport limit.

A common voltage shift of the two B contacts is a symmetry of the semiconductor block. Energies shift by the opposite signed amount, while densities and currents stay unchanged. The actual Faradaic reactions keep their RHE reference and do not share that invariance. The validator therefore restores the absolute catalyst potentials and re-solves before exporting physical RHE-referenced energies. Gauge-specific JV energies are labelled `*_gauge_eV`.

## 8. Acceptance checks and numerical interpretation

`validation_checks.audit_state()` reconstructs energy-form carrier statistics, the band gap and all four transfer boundaries from the solution. It checks total-current constancy, both catalyst balances and the exact integrated identity

$$J_{\rm gen}=J_{\rm sem}+[-J_p(0)-J_n(L)]+q\int_0^L R\,dx.$$

For forward water splitting the bracketed term is the contact recombination current. The integral uses the trapezoidal rule on 2,401 points. The maximum integrated discrepancy is 10⁻⁶ A/m². The code checks boundary transfer to 10⁻⁶ A/m² and spatial uniformity of total current to 10⁻⁸ A/m². Both catalyst balances must close to 10⁻⁶ A/m², tightened to 10⁻⁸ A/m² for the baseline BA and open-circuit states.

The validation files also give the sampled spline defect and the current reconstructed from quasi-Fermi-level gradients. Large carrier densities can amplify small derivative errors in the reconstructed current. Separate mesh and quadrature checks quantify their effect on the reported results.

The profile comparisons use relative errors for densities and absolute errors for energies and currents. The tolerance for matching sensitivity points is 10⁻⁶ in the reported units. The thickness comparisons use 10⁻⁷. Missing grid points, nonfinite results in required columns and failed tolerances stop the run.

## 9. Independent comparison with Figure 2 and Table S8

[The checker](../code/check_figure2a.py) reads [Table S8](../verification/Table_S8.tex), the [vector artwork](../verification/Figure_2.pdf) and the calculated CSVs after the solve.

- Table S8. The checker compares each printed number at its own decimal precision and checks whether each architecture exceeds the reversible voltage and supports a forward OWS state.
- Figure 2a. The checker uses the vertical axis ticks to reconstruct energies relative to Pt. The tolerance is 0.0002 eV at the vector vertices and 0.00002 eV for the catalyst and redox markers. Between vertices, the plotted line must remain within half the printed stroke width of the calculated profile.
- Figure 2b. The checker uses both axes to read the six marker centers. The voltage and current tolerances are 0.00002 V and 0.00002 mA cm⁻². The checker also compares the printed labels at their displayed precision.

## References

The physical definitions and equations are in the supplied SI, particularly `eq:energy-potential-map`, `eq:poisson`, `eq:dd`, `eq:carriertransfer`, `eq:transfer-signs`, `eq:adaptivebc`, `eq:buriedbc`, `eq:faradaic` and `eq:current-balance`.

T. J. Mills, F. Lin and S. W. Boettcher, Physical Review Letters **112**, 148304 (2014), DOI: 10.1103/PhysRevLett.112.148304, supplies the reversible constant-DOS transfer framework.

SciPy 1.17 `solve_bvp` documentation describes the implemented collocation algorithm and residual definitions: https://docs.scipy.org/doc/scipy-1.17.0/reference/generated/scipy.integrate.solve_bvp.html . See also J. Kierzenka and L. F. Shampine, ACM Transactions on Mathematical Software **27**, 299–316 (2001), DOI: 10.1145/502800.502801.

NumPy documents `trapezoid` as introduced in 2.0: https://numpy.org/doc/stable/reference/generated/numpy.trapezoid.html . The requirements reflect the function actually used here.
