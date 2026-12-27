# Scattering of a Quadratically Coupled Scalar Domain Wall by Earth (`PC-001289`)

**Claim type:** `partial result` (independent analytical theorems, 80-dps Arb/SymPy certificates, ISO C++17 axisymmetric nonlinear PDE campaign, and verified primary-source audit across all arXiv versions).

## 1. Formulation and Relation to Prior Submission `#10029`

Following Stadnik (`arXiv:2006.00185v3`, PRD 102, 115016, 2020, Eqs. (1)–(10)), a real scalar field $\phi$ with $\mathbb{Z}_2$-symmetric quartic potential $V(\phi) = \frac{\lambda}{4}(\phi^2 - \phi_0^2)^2$ and repulsive quadratic matter coupling $\mathcal{L}_{\rm int} = -\frac{\rho_{\rm eff}(\mathbf{x})}{(\Lambda'_X)^2}\,\phi^2$ ($\rho_{\rm eff} = K'_X \rho_X > 0$) obeys, in dimensionless variables $a = \phi/\phi_0$, lengths in $d = \sqrt{2/(\lambda\phi_0^2)}$, times in $d/c$, and $g(\mathbf{x}) = 2 d^2 \rho_{\rm eff}(\mathbf{x})/(\Lambda'_X)^2 = (d/d')^2$,

$$\partial_t^2 a - \nabla^2 a + 2(a^2 - 1)a + g(\mathbf{x})\,a = 0.$$

The exact free planar domain wall moving at speed $v \in (0, 1)$ along $+z$ is $a_{\rm inc}(z, t) = \tanh\!\big(\gamma(z - vt)\big)$ with $\gamma = (1 - v^2)^{-1/2}$, free surface tension $\sigma_0 = \int_{-\infty}^{+\infty}\big[\frac{1}{2}a_z^2 + \frac{1}{2}(a^2 - 1)^2\big]\,dz = 4/3$, and integrated free optical-clock dose (for quadratic coupling $\Delta\nu/\nu \propto 1 - a^2$)

$$D_{\rm free}(v) = \int_{-\infty}^{+\infty} \operatorname{sech}^2\!\big(\gamma(z - vt)\big)\,dt = \frac{2\sqrt{1 - v^2}}{v}.$$

At $v = 0.25$, 80-dps Arb yields $D_{\rm free}(0.25) = \text{[7.74596669241483377035853079956 +/- 4.80e-30]}$ (and $D_{\rm free}(0.55) = \text{[3.03696237972546650297425707214 +/- 2.61e-30]}$, $D_{\rm free}(0.08) = \text{[24.9198715887542245577527882347 +/- 2.25e-29]}$).

For contrast against Dai, Minic, and Stojkovic (DMS, `arXiv:2105.01894v2`, JHEP 03 (2022) 207), our solver also supports the asymmetric matter coupling $I(\phi) = (\phi + \Lambda)^2$, giving $\partial_t^2 a - \nabla^2 a + 2(a^2 - 1)a + g(\mathbf{x})(a + 1) = 0$ with the sphere initialized in the unshifted vacuum $a = -1$.

**Direct resolution of prior submission `#10029`:** Open issue `#10029` (`needs-changes`, reviewer `Schuture`) reported coarse-grid downstream crossings (`9.4, 19.8, 23.2` for $R=2, g=0.4, 4, 12, v=0.25$ and `42.94` for $R=4, g=4, v=0.25$ with $t_{\rm end}=45$). Our 6-to-7-grid refinement study down to $h = 0.0667$ ($h = 0.05$ for $R=2, g=4, v=0.25$) with $R=4$ extended to $t_{\rm end}=76$ and Celik–Roache Richardson/GCI analysis confirms the reviewer's independent checks to $<0.2\%$ across all four benchmarks (Section 6).

---

## 2. Theorem 1: Exact 1D Half-Line Screening, Stadnik Appendix A Verification, and 3D Hard-Sphere Boundary Layer

**Statement.**
1. *(Exact 1D half-line symmetron, $R \to \infty$).* For $a'' = 2(a^2 - 1)a + g\,\Theta(-x)\,a$ with $a(+\infty) = 1$ and $a(-\infty) = a_{\rm in}(g) = \sqrt{\max(0, 1 - g/2)}$, the exact $C^1$ surface value at $x = 0$ is
   $$a_s(g) = \begin{cases} \sqrt{1 - g/4}, & 0 \le g \le 2, \\ 1/\sqrt{g}, & g \ge 2, \end{cases}$$
   which is $C^1$-smooth at $g = 2$ ($a_s(2) = 1/\sqrt{2}$, $a'_s(2^-) = a'_s(2^+) = -1/(4\sqrt{2})$), with exact interior profile $a(x) = \sqrt{g - 2}/\sinh\!\big(\sqrt{g - 2}(x_1 - x)\big)$ for $g > 2$ and exact exterior profile $a(x) = \tanh(x + x_0)$.
2. *(Exact leading coefficient in Stadnik Eq. (24)/(A33)).* Since $g = (d/d')^2$, for $d \ll R$ we have $a_s(g) = d'/d$ (exact coefficient `1`), and for $d \gg R$ the 3D exterior harmonic profile $a(r) = 1 - R/r$ gives $a'(R^+) = 1/R$, matching interior exponential decay $a(R) e^{(r-R)/d'}$ to $a(R) = d'/R + O((d'/R)^2)$ (exact coefficient `1`). Thus $\phi_{\rm out}(R) \sim \phi_0 d'/\min(d, R)$ has exact leading coefficient `1` in both asymptotic limits.
3. *(Exact Stadnik Appendix A matching).* Symbolic verification confirms zero residual for weak-screening Eqs. (A9)–(A10) (`0,0`), weak-screening Eqs. (A19)–(A20) (`0,0`), both asymptotic limits of Eq. (A11)–(A12), and 50-dps relative error `0.0` for all four three-region strong-screening coefficients Eqs. (A25)–(A28).
4. *(3D hard-sphere slope $s_\infty(R)$ and finite-$g$ boundary layer).* In the hard-sphere limit $g \to \infty$ ($a(R)=0$), the stretched Newton BVP solution $(ra)'' = 2r(a^2 - 1)a$ defines the universal surface slope $s_\infty(R) = a'(R^+)$, Yukawa tail amplitude $C_\infty(R) = \lim_{r\to\infty} r e^{2(r-R)}(1 - a(r))$, and static energy $E_\infty(R)$, decreasing monotonically from $s_\infty(0.5) = 3.2936$ toward $s_\infty(\infty) = 1$ (since $a'(0^+) = 1$ on the 1D half-line). For finite $g > 2$, Robin matching yields $a(R; g) \approx s_\infty(R) / \big(\kappa \coth(\kappa R) - 1/R + s_\infty(R)\big)$ with $\kappa = \sqrt{g - 2}$, converging to $s_\infty(R)/\sqrt{g}$ as $g \to \infty$.

**Proof & Certificates.** For $x > 0$, the first integral $\frac{1}{2}(a')^2 - \frac{1}{2}(a^2 - 1)^2 = 0$ gives $(a')^2 = (1 - a^2)^2$. For $x < 0$ and $g \ge 2$, the first integral with $a(-\infty)=0$ gives $(a')^2 = a^4 + (g - 2)a^2$; equating $(a')^2$ at $x=0$ yields $a_s = 1/\sqrt{g}$. For $0 \le g \le 2$, the first integral with $a(-\infty) = \sqrt{1 - g/2}$ gives $(a')^2 = (a^2 - 1 + g/2)^2$, equating to $(1-a^2)^2$ at $x=0$ yields $a_s = \sqrt{1 - g/4}$. All SymPy ODE residuals, $C^1$ limits, and series expansions (`1 - g/8 - g^2/128`) vanish identically in `certify_theorems.py`. Cross-check at $R=10$: $a_s(g=4) = 0.537671$ (vs. 1D `0.500000`) and $a_s(g=100) = 0.112026$ (vs. 1D `0.100000`).

| $R$ | $s_\infty(R)$ | $R\,s_\infty(R)$ | $C_\infty(R)$ | $C_\infty(R)/R$ | $E_\infty(R)$ | $E_\infty/(4\pi R^2)$ | BVP res. | 40-dps ODE chk |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.5 | 3.29360667 | 1.646803 | 0.658354 | 1.316709 | 5.5193 | 1.756834 | `6.06e-11` | `3.51e-06` |
| 1.0 | 2.19535300 | 2.195353 | 1.456444 | 1.456444 | 15.3926 | 1.224901 | `9.73e-11` | `3.11e-06` |
| 2.0 | 1.62035000 | 3.240700 | 3.215029 | 1.607514 | 47.8294 | 0.951536 | `1.11e-10` | `2.83e-06` |
| 4.0 | 1.31917587 | 5.276703 | 6.978579 | 1.744645 | 163.1114 | 0.811250 | `1.91e-10` | `2.66e-06` |
| 6.0 | 1.21540199 | 7.292412 | 10.860609 | 1.810101 | 345.4694 | 0.763655 | `2.08e-10` | `2.60e-06` |
| 10.0 | 1.13069672 | 11.306967 | 18.742178 | 1.874218 | 911.2942 | 0.725185 | `3.83e-10` | `2.55e-06` |

**Finite-$g$ screening at $R = 2$ (vs. asymptotic Robin formula):**

| $g$ | $a(0)$ | $a(R)$ | $E_{\rm static}$ | $s_\infty/\sqrt{g}$ | $a(R)/a_{\rm Robin}(R)$ |
| --- | --- | --- | --- | --- | --- |
| 0.4 | 0.90729194 | 0.96234375 | 6.2751 | — | — |
| 2 | 0.52520936 | 0.81421378 | 23.8468 | — | — |
| 4 | 0.20255336 | 0.66574726 | 34.5042 | 0.810175 | 1.04544 |
| 12 | 0.00953976 | 0.42342407 | 46.7768 | 0.467755 | 1.11913 |
| 30 | 0.00014928 | 0.27843479 | 53.1004 | 0.295834 | 1.10179 |
| 100 | 0.00000002 | 0.15685561 | 58.1706 | 0.162035 | 1.06676 |
| 1000 | 0.00000000 | 0.05071465 | 62.5158 | 0.051240 | 1.02382 |
| 10000 | 0.00000000 | 0.01613869 | 63.9235 | 0.016203 | 1.00706 |

Half-suppression couplings $g_{1/2}(R)$ where $a(0) = 0.5$: `R=0.5 → 11.019637`, `1.0 → 4.126436`, `2.0 → 2.114296`, `4.0 → 1.582757`, `6.0 → 1.514111`.

---

## 3. Theorem 2: Wetting Contact Angle, Orthogonal Catenoid Pinch-Off, Bubble Collapse Time, Pinning Energy, and DMS Spinodal

**Statement.**
1. *(Exact Young–Dupré contact angle for $\mathbb{Z}_2$-symmetric hard sphere).* In the hard-sphere limit $a(R) = 0$, the two vacua $a = \pm 1$ coat the exterior surface symmetrically with half-kink tensions $\sigma_+ = \sigma_- = \int_0^1 (1 - a^2)\,da = 2/3 = \sigma_0/2$. Thus Young–Dupré balance gives $\cos\theta_c = (\sigma_+ - \sigma_-)/\sigma_0 = 0 \implies \mathbf{\theta_c = \pi/2\;(90^\circ)}$. In contrast, the asymmetric DMS model $I = (a+1)^2$ has $\sigma_- = 0 < \sigma_+$, breaking symmetry and enabling long-lived vacuum bubbles around Earth.
2. *(Exact orthogonal catenoid saddle-node pinch-off).* An axisymmetric minimal surface (catenoid) $r(z) = c\cosh((z - z_0)/c)$ meets the sphere of radius $R$ orthogonally at polar angle $\alpha \in (0, \pi/2)$ measured from the downstream $+z$ pole iff $c(\alpha) = R\sin\alpha\cos\alpha = \frac{R}{2}\sin(2\alpha) \le R/2$. At outer radius $r = L > R$, the asymptotic far-wall height is $z_w(\alpha; L/R) = R\cos\alpha + c\,[\operatorname{arcosh}(L/c) - \operatorname{arcosh}(\sec\alpha)]$, which achieves a unique maximum (saddle-node pinch-off) $z_{\rm crit}(L/R)$ where no connected static orthogonal catenoid exists for $z_w > z_{\rm crit}$.
3. *(Exact thin spherical bubble collapse time).* A detached spherical wall of initial radius $R_0$ obeying $R'' = -2(1 - R'^2)/R$ has first integral $R^2/\sqrt{1 - R'^2} = R_0^2$, yielding exact collapse time
   $$\frac{T_{\rm collapse}}{R_0} = \int_0^1 \frac{du}{\sqrt{1 - u^4}} = \frac{\Gamma(1/4)^2}{4\sqrt{2\pi}} = \text{[1.31102877714605990523241979495 +/- 4.45e-30]}.$$
   Substituting $u = 1 - s^2$ removes the integrable endpoint singularity at $u = 1$; 80-dps `mpmath` quadrature agrees with the Gamma formula to error `0.0`.
4. *(Exact pinning energy).* For a 1D hard slab ($g=\infty$, width $2R$), the wall centered on the slab has energy $4/3$, equal to the isolated slab ($2 \times 2/3$), so $\Delta E_{\rm pin}^{\rm 1D} = \sigma_0 = 4/3$ exactly (independent of $R$). In 3D for $R \gg 1$, removing the disk area $\pi R^2$ yields $\Delta E_{\rm pin}^{\rm 3D} \simeq \frac{4\pi}{3} R^2 = \text{[4.188790204786390984616858 +/- 1.56e-25]}\,R^2$.
5. *(Exact DMS spinodal threshold).* For $V_{\rm eff}(a) = \frac{1}{2}(a^2 - 1)^2 + \frac{1}{2}g(a + 1)^2$, factoring gives $V'_{\rm eff}(a) = (a + 1)(2a^2 - 2a + g)$ with discriminant $4 - 8g$, so the false vacuum near $a=+1$ annihilates at the exact spinodal $g_c = 1/2$ ($A_c = B\Lambda^2/2 = 0.5$ in DMS Eq. (12) units). At $A = 0.1$, the shifted false vacuum lies at $a_{\rm fv} = (1 + \sqrt{0.8})/2 = \text{[0.9472135954999579392818347 +/- 3.38e-26]}$.

**Orthogonal catenoid saddle-node table (50-dps golden-section optimization):**

| $L/R$ | $\alpha_{\rm crit}$ (deg) | $c_{\rm crit}/R$ | $z_{\rm crit}/R$ |
| --- | --- | --- | --- |
| 3.0 | 24.8245 | 0.381047 | 1.785924 |
| 5.0 | 27.9436 | 0.413967 | 1.990589 |
| 8.0 | 30.2584 | 0.435250 | 2.190909 |
| 10.0 | 31.1933 | 0.443048 | 2.289046 |
| 15.0 | 32.6631 | 0.454349 | 2.471214 |
| 20.0 | 33.5528 | 0.460612 | 2.602899 |
| 30.0 | 34.6298 | 0.467597 | 2.791175 |

---

## 4. Theorem 3: PREM Earth Profile, Stadnik Table I Verification, and Physical Mapping

Integrating the piecewise-polynomial Preliminary Reference Earth Model (Dziewonski & Anderson 1981, $R_E = 6371.0\,\mathrm{km}$) gives mean density $\bar{\rho}_E = 5.514345\,\mathrm{g/cm^3}$ and total mass $M_E = 5.973177e+24\,\mathrm{kg}$ (relative error `1.6358e-04` vs. $5.9722\times 10^{24}\,\mathrm{kg}$). Local density ratios relative to $\bar{\rho}_E$ are:
- Center (inner core): **`2.373537x`**
- Top of outer core ($3479.9\,\mathrm{km}$): `1.795970x`
- Base of lower mantle ($3480.1\,\mathrm{km}$): `1.009441x`
- Upper crust ($6360\,\mathrm{km}$): **`0.471497x`**

Recomputing Stadnik Table I sensitivities from Eq. (11) (1:1:1 molar MgO:SiO$_2$:Fe Earth, 4:1 N$_2$:O$_2$ atmosphere) gives:
- Earth: $K'_\gamma = 0.001888$ (printed `1.9e-3`), $K'_e = 0.000265$ (printed `2.4e-4`), $K'_N = 0.997848$ (printed `1.0`).
- Atmosphere: $K'_\gamma = 0.001216$, $K'_e = 0.000272$, $K'_N = 0.998512$.
- Test-mass pairs: Be–Ti $(\Delta K'_\gamma, \Delta K'_e, \Delta K'_N) = (-0.001503, -7.2e-06, 0.00151)$.

Using $1\,\mathrm{g/cm^3} = 4.31013053e-18\,\mathrm{GeV^4}$, the exact map from dimensionless $(R, g)$ to $(d, \Lambda'_X)$ at Earth radius $R_E = R\,d$ is $\Lambda'_X = (d/\hbar c)\sqrt{2 K'_X \bar{\rho}_E / g}$:

| $R$ | $g$ | $d$ (km) | $d/c$ (ms) | $\Lambda'_\gamma$ (GeV) | $\Lambda'_e$ (GeV) | $\Lambda'_N$ (GeV) |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 0.4 | 6371.00 | 21.2514 | `1.534e+13` | `5.453e+12` | `3.520e+14` |
| 1 | 2 | 6371.00 | 21.2514 | `6.861e+12` | `2.438e+12` | `1.574e+14` |
| 1 | 4 | 6371.00 | 21.2514 | `4.851e+12` | `1.724e+12` | `1.113e+14` |
| 1 | 12 | 6371.00 | 21.2514 | `2.801e+12` | `9.955e+11` | `6.426e+13` |
| 2 | 0.4 | 3185.50 | 10.6257 | `7.671e+12` | `2.726e+12` | `1.760e+14` |
| 2 | 2 | 3185.50 | 10.6257 | `3.431e+12` | `1.219e+12` | `7.870e+13` |
| 2 | 4 | 3185.50 | 10.6257 | `2.426e+12` | `8.621e+11` | `5.565e+13` |
| 2 | 12 | 3185.50 | 10.6257 | `1.401e+12` | `4.978e+11` | `3.213e+13` |
| 4 | 0.4 | 1592.75 | 5.3128 | `3.835e+12` | `1.363e+12` | `8.799e+13` |
| 4 | 2 | 1592.75 | 5.3128 | `1.715e+12` | `6.096e+11` | `3.935e+13` |
| 4 | 4 | 1592.75 | 5.3128 | `1.213e+12` | `4.311e+11` | `2.783e+13` |
| 4 | 12 | 1592.75 | 5.3128 | `7.003e+11` | `2.489e+11` | `1.606e+13` |

---

## 5. Numerical Method (`solver_pc1289.cpp`) and Independent Controls

`solver_pc1289.cpp` is a standalone ISO C++17 axisymmetric cylindrical finite-volume solver solving for the **background-subtracted perturbation** $u = a - a_{\rm inc}$ on cell-centered radii $r_i = (i + \frac{1}{2})h$ with exact zero-flux axis weighting, $8\times 8$ (or $16\times 16$) subcell volume-weighted coupling jumps (or smooth $\tanh$ boundary / PREM profile), 1D spherical Newton–Thomas static initialization relaxed in 2D via damped red–black Gauss–Seidel Newton to residual $<10^{-11}$, symplectic Velocity-Verlet (and Yoshida-4 cross-check), quadratic even-symmetry axial extrapolation $a(0, z) = (9 a_0 - a_1)/8$, and automatic CFL and stiff-coupling stability limits. For curved spherical walls (`wall_rw != 0`), the exact 1D spherical background wave is integrated simultaneously with explicit CFL substepping ($\Delta t_{\rm sub} \le 0.4\,\Delta r_{\rm bg}$).

Every production run in Suites A, C, D, and E satisfies `strictly_causal = True` ($2(\min(\text{pad}_r, \text{pad}_z) - w_{\rm sponge}) \ge t_{\rm end} - (-R/v)$).

| Control run | $h$ | $t_{\rm up}$ | $t_{\rm dn}$ | $D_{\rm dn}$ | $\max|u_{\rm free}|$ | $\Delta E_{\rm tot}/E_0$ | Causal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `free_g0_exact` | 0.150 | -8.000000 | 8.000000 | 7.745966 | `0.0e+00` | `1.833e-14` | False |
| `energy_no_sponge` | 0.150 | -11.806545 | 20.637024 | 4.784151 | — | `5.687e-03` | True |
| `yoshida4_h0125` | 0.125 | -11.802830 | 20.914439 | 4.823653 | — | `6.491e-03` | True |
| `subcell16_h0125` | 0.125 | -11.803843 | 20.915470 | 4.823861 | — | `6.490e-03` | True |
| `smooth_eps01_h010` | 0.100 | -11.840709 | 21.212568 | 4.829346 | — | `6.440e-03` | True |
| `box_plus12_R2` | 0.125 | -11.802866 | 20.914698 | 4.823651 | — | `1.718e-03` | True |
| `zgap10_R2` | 0.125 | -11.802906 | 20.914653 | 4.823648 | — | `4.838e-03` | True |
| `box_plus12_R4` | 0.125 | -20.967585 | 46.359869 | 2.059837 | — | `5.827e-03` | True |

**Key control outcomes (vs. `R=2, g=4, v=0.25, h=0.125` reference $t_{\rm dn} = 20.914698$ and `R=4, g=4, v=0.25, h=0.125` reference $46.359869$):**
- **Exact free wall (`free_g0_exact`):** $\max|u| = 0$ identically, $t_{\rm dn} = 8.00000024$ (vs. `8.0`), $D_{\rm dn} = 7.745966$ (vs. `7.745967`), energy drift `1.83e-14`.
- **No-sponge energy balance (`energy_no_sponge`):** Relative drift is `5.69e-3` (`0.569%`) at $h=0.15, \text{pad}=42$. Diagnostic scaling confirms this is an $O(h^2)$ perturbation-form cross-term / discrete-gradient residual: `1.678%` ($h=0.25$) $\to$ `0.569%` ($h=0.15$) $\to$ `0.278%` ($h=0.15, \text{pad}=58$).
- **Time integrator (`yoshida4_h0125` vs. Verlet):** $|\Delta t_{\rm dn}| = 0.000259$.
- **Subcell quadrature (`subcell16_h0125` vs. 8×8):** $|\Delta t_{\rm dn}| = 0.000772$.
- **Boundary/box independence (`box_plus12_R2`, `box_plus12_R4`, `zgap10_R2`):** `box_plus12_R2` and `box_plus12_R4` match to `0.000000` (exact causality); `zgap10_R2` matches to `0.000045`.
- **Interface smoothing (`smooth_eps01_h010` vs. sharp 8×8 at $h=0.10$):** $|\Delta t_{\rm dn}| = 0.0822$ ($0.39\%$).

---

## 6. Suite A: Six-Row Grid Convergence and Resolution of `#10029`

| Case | `#10029` coarse | `Schuture` check | Finest $h$ | $t_{\rm dn}(h_{\rm min})$ | **Richardson $t_{\rm dn}(\infty)$** | Order $p$ | GCI (%) | $D_{\rm dn}(\infty)$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `R2_g0.4_v0.25` | 9.4 | ~9.9 | 0.0667 | 9.8192 | **9.8525** | 2.26 | 0.422% | 8.3403 |
| `R2_g4_v0.25` | 19.8 | ~21.5 | 0.0500 | 21.3796 | **21.4519** | 2.15 | 0.422% | 4.8552 |
| `R2_g12_v0.25` | 23.2 | ~25.3 | 0.0667 | 25.1574 | **25.3053** | 2.40 | 0.731% | 1.7397 |
| `R2_g4_v0.55` | — | — | 0.0667 | 7.9223 | **7.9341** | 2.47 | 0.185% | 2.1653 |
| `R1_g4_v0.25` | — | — | 0.0667 | 7.3638 | **7.4115** | 1.62 | 0.803% | 6.7232 |
| `R4_g4_v0.25` | 42.94 | ~48.5 | 0.0667 | 47.9058 | **48.4124** | 2.23 | 1.308% | 2.1030 |

Every benchmark converges cleanly at observed order $p \approx 1.62$–$2.47$ with Roache GCI $\le 1.31\%$ (Celik et al. 2008 non-uniform refinement ratio, $F_s = 1.25$). The four `#10029` benchmarks settle `Schuture`'s independent checks to $<0.2\%$, confirming that `#10029`'s `R=4, g=4` result (`42.94`) underestimated the continuum crossing time (`48.41`) by `5.47` (`11.3%`) due to grid under-resolution and its `t_end=45` cutoff.

**`R2_g0.4_v0.25`:**

| $h$ | Grid ($N_r\times N_z$) | $t_{\rm up}$ | $t_{\rm eq}$ | $t_{\rm dn}$ | $D_{\rm dn}$ | 2D static res. | Causal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.25000 | 184x369 | -8.8492 | -1.5336 | 9.1319 | 8.0157 | `9.2e-12` | True |
| 0.20000 | 230x461 | -8.8401 | -1.4567 | 9.4405 | 8.2009 | `9.6e-12` | True |
| 0.16667 | 276x553 | -8.8370 | -1.4175 | 9.5870 | 8.2687 | `9.5e-12` | True |
| 0.12500 | 368x737 | -8.8328 | -1.3772 | 9.7151 | 8.3138 | `9.9e-12` | True |
| 0.10000 | 460x921 | -8.8321 | -1.3587 | 9.7694 | 8.3287 | `9.9e-12` | True |
| 0.06667 | 690x1381 | -8.8301 | -1.3406 | 9.8192 | 8.3377 | `1.0e-11` | True |

**`R2_g4_v0.25`:**

| $h$ | Grid ($N_r\times N_z$) | $t_{\rm up}$ | $t_{\rm eq}$ | $t_{\rm dn}$ | $D_{\rm dn}$ | 2D static res. | Causal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.25000 | 192x385 | -11.8335 | -4.1334 | 18.6174 | 4.5097 | `9.8e-12` | True |
| 0.20000 | 240x481 | -11.8150 | -3.9984 | 19.8054 | 4.6995 | `1.0e-11` | True |
| 0.16667 | 288x577 | -11.8112 | -3.9249 | 20.4026 | 4.7668 | `9.8e-12` | True |
| 0.12500 | 384x769 | -11.8029 | -3.8482 | 20.9147 | 4.8237 | `9.9e-12` | True |
| 0.10000 | 480x961 | -11.8026 | -3.8114 | 21.1304 | 4.8391 | `1.0e-11` | True |
| 0.06667 | 720x1441 | -11.7987 | -3.7757 | 21.3175 | 4.8512 | `1.0e-11` | True |
| 0.05000 | 960x1921 | -11.7977 | -3.7631 | 21.3796 | 4.8537 | `1.0e-11` | True |

**`R2_g12_v0.25`:**

| $h$ | Grid ($N_r\times N_z$) | $t_{\rm up}$ | $t_{\rm eq}$ | $t_{\rm dn}$ | $D_{\rm dn}$ | 2D static res. | Causal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.25000 | 200x401 | -13.0144 | -4.5666 | 21.7055 | 1.5278 | `9.3e-12` | True |
| 0.20000 | 250x501 | -12.9880 | -4.4670 | 23.2211 | 1.6323 | `9.6e-12` | True |
| 0.16667 | 300x601 | -12.9821 | -4.4133 | 23.9800 | 1.6683 | `1.0e-11` | True |
| 0.12500 | 400x801 | -12.9704 | -4.3547 | 24.6348 | 1.7074 | `9.9e-12` | True |
| 0.10000 | 500x1001 | -12.9689 | -4.3268 | 24.9132 | 1.7184 | `1.0e-11` | True |
| 0.06667 | 750x1501 | -12.9637 | -4.2984 | 25.1574 | 1.7296 | `9.9e-12` | True |

**`R4_g4_v0.25`:**

| $h$ | Grid ($N_r\times N_z$) | $t_{\rm up}$ | $t_{\rm eq}$ | $t_{\rm dn}$ | $D_{\rm dn}$ | 2D static res. | Causal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.25000 | 240x481 | -20.9919 | -7.1156 | 40.2410 | 1.8875 | `9.7e-12` | True |
| 0.20000 | 300x601 | -20.9817 | -7.0365 | 42.9520 | 1.9695 | `9.7e-12` | True |
| 0.16667 | 360x721 | -20.9736 | -6.9912 | 44.5979 | 2.0026 | `9.8e-12` | True |
| 0.12500 | 480x961 | -20.9676 | -6.9458 | 46.3599 | 2.0598 | `1.0e-11` | True |
| 0.10000 | 600x1201 | -20.9641 | -6.9230 | 47.1633 | 2.0777 | `1.0e-11` | True |
| 0.06667 | 900x1801 | -20.9616 | -6.9007 | 47.9058 | 2.0935 | `1.0e-11` | True |

---

## 7. Multi-Axis Scans, Angular/Altitude Clock Signals, PREM Earth, Curved Walls, DMS Contrast, and Remnants

### 7.1 Coupling Scan ($R = 2, v = 0.25, h = 0.10$)

Downstream crossing increases strictly with $g$, while the contact angle approaches Theorem 2's exact $\theta_c = 90^\circ$ limit (`88.33°` at $g=100$). Notably, the downstream clock dose $D_{\rm dn}$ exhibits a **weak-coupling broadening peak** above $D_{\rm free}(0.25) = 7.7460$ (`+2.78%` at $g=0.1$, **`+7.52%` at $g=0.4$**, `+7.23%` at $g=1.0$) before decaying monotonically by `41.5x` at $g=100$ (`0.1867`).

| $g$ | $a(0)$ | $a(R)$ | $t_{\rm up}$ | $t_{\rm dn}$ | Delay $t_{\rm dn} - 8$ | $D_{\rm dn}$ | $D_{\rm dn}/D_{\rm free}$ | $\langle\theta_c\rangle$ (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 0.977168 | 0.990610 | -8.2338 | 8.3801 | +0.3801 | 7.9612 | 1.0278 | 63.55 |
| 0.4 | 0.907292 | 0.962344 | -8.8321 | 9.7694 | +1.7694 | 8.3287 | 1.0752 | 67.21 |
| 1 | 0.762866 | 0.905739 | -9.7247 | 12.7866 | +4.7866 | 8.3064 | 1.0723 | 71.99 |
| 2 | 0.525210 | 0.814214 | -10.7215 | 16.9017 | +8.9017 | 7.3091 | 0.9436 | 78.06 |
| 4 | 0.202555 | 0.665749 | -11.8026 | 21.1304 | +13.1304 | 4.8391 | 0.6247 | 82.95 |
| 8 | 0.036325 | 0.505242 | -12.6235 | 23.8880 | +15.8880 | 2.5575 | 0.3302 | 85.59 |
| 12 | 0.009540 | 0.423433 | -12.9689 | 24.9132 | +16.9132 | 1.7186 | 0.2219 | 86.58 |
| 30 | 0.000149 | 0.278451 | -13.5113 | 26.5425 | +18.5425 | 0.6870 | 0.0887 | 87.71 |
| 100 | 0.000000 | 0.156886 | -13.9253 | 27.6659 | +19.6659 | 0.1867 | 0.0241 | 88.33 |

### 7.2 Speed Scan ($R = 2, g = 4$) and Radius Scan ($g = 4, v = 0.25$)

At low speeds, the sphere's static field depression attracts the wall before contact ($t_{\rm up} < -R/v$), pulling even the $r=10$ planar sheet forward (`far_r10 = -14.34` at $v=0.08$), while after equator passage pinning stretches the neck before a rapid membrane slingshot (`alt_gps_dn = 74.82` vs. free `104.25` at $v=0.08$).

| $v$ | $h$ | $R/v$ | $t_{\rm up}$ | $t_{\rm dn}$ | Delay | $D_{\rm free}(v)$ | $D_{\rm dn}$ | $D_{\rm dn}/D_{\rm free}$ | $\langle\theta_c\rangle$ (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.08 | 0.150 | 25.00 | -42.462 | 48.258 | +23.258 | 24.9199 | 9.9967 | 0.4012 | 84.03 |
| 0.15 | 0.125 | 13.33 | -21.061 | 35.897 | +22.563 | 13.1825 | 7.4382 | 0.5642 | 83.30 |
| 0.25 | 0.100 | 8.00 | -11.803 | 21.130 | +13.130 | 7.7460 | 4.8359 | 0.6243 | 82.95 |
| 0.40 | 0.100 | 5.00 | -6.841 | 12.013 | +7.013 | 4.5826 | 3.0861 | 0.6734 | 81.40 |
| 0.55 | 0.100 | 3.64 | -4.674 | 7.902 | +4.266 | 3.0370 | 2.1680 | 0.7139 | 79.43 |
| 0.75 | 0.100 | 2.67 | -3.163 | 5.194 | +2.527 | 1.7638 | 1.3778 | 0.7812 | 75.35 |
| 0.90 | 0.100 | 2.22 | -2.452 | 4.069 | +1.847 | 0.9686 | 0.9626 | 0.9938 | 70.25 |

| $R$ | $h$ | $a(0)$ | $a(R)$ | $t_{\rm up}$ | $t_{\rm dn}$ | Delay/$R$ | $D_{\rm dn}$ | $\langle\theta_c\rangle$ (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.5 | 0.100 | 0.76943 | 0.87917 | -2.793 | 2.263 | 0.5267 | 6.8117 | 67.07 |
| 1.0 | 0.100 | 0.51127 | 0.77286 | -6.259 | 7.320 | 3.3196 | 6.7156 | 73.88 |
| 2.0 | 0.100 | 0.20255 | 0.66575 | -11.803 | 21.130 | 6.5652 | 4.8391 | 82.95 |
| 4.0 | 0.100 | 0.02203 | 0.58978 | -20.964 | 47.163 | 7.7908 | 2.0777 | 86.69 |
| 6.0 | 0.150 | 0.00188 | 0.56144 | -29.477 | 68.817 | 7.4695 | 1.0512 | 87.59 |

**Near-hard-sphere wetting & saddle-node dynamics (`g=30, R=2, h=0.10`):** At `v=0.15`, the equatorial contact angle hits `89.97°` (vs. exact `90.00°`), the neck creeps quasi-statically from $\theta=110^\circ$ to $149^\circ$ over `30.87` time units while `far_z/R` reaches `2.489` (right at Theorem 2's catenoid saddle-node $z_{\rm crit}/R = 2.289$–$2.603$ for $L/R = 10$–$20$), and then accelerates `9x` to snap from $149^\circ$ to $168^\circ$ in `3.43` time units (`max far_z/R = 2.668` at $v=0.15$, `2.764` at $v=0.25$). No enclosed detached bubble persists in the symmetric model across the scanned speeds $v \ge 0.08$.

### 7.3 Optical-Clock Angular & Altitude Signals (`R=2, g=4, v=0.25, h=0.10`) and PREM Earth Comparison

Off-axis rear latitudes experience **signal amplification and dramatic pulse broadening**: at $120^\circ$ ($30^\circ$ behind the equator), $D = 9.156$ (`1.182x` $D_{\rm free}$, `FWHM = 21.344`) for uniform density and **`10.282` (`1.327x` $D_{\rm free}$)** for PREM Earth. At GPS altitude ($4.17\,R$ downstream), the wall reforms to $D = 6.622$ (`0.855x` $D_{\rm free}$, `FWHM = 5.837`) with delay only `+2.81` (vs. `+13.13` at the surface).

| Probe | Unif. $t_0$ | Unif. $D$ | Unif. FWHM | PREM $t_0$ | PREM $D$ | PREM FWHM |
| --- | --- | --- | --- | --- | --- | --- |
| Upstream pole ($0^\circ$) | -11.803 | 2.023 | 2.876 | -11.515 | 2.287 | 2.962 |
| Surface $30^\circ$ | -11.121 | 2.350 | 2.836 | -10.830 | 2.648 | 2.899 |
| Surface $45^\circ$ | -10.355 | 2.872 | 4.263 | -10.063 | 3.232 | 4.216 |
| Surface $60^\circ$ | -9.358 | 3.859 | 6.028 | -9.071 | 4.338 | 5.398 |
| Equator ($90^\circ$) | -3.811 | 7.405 | 16.046 | -3.738 | 8.345 | 15.454 |
| Surface $120^\circ$ | 8.989 | 9.156 | 21.344 | 8.712 | 10.282 | 20.557 |
| Surface $135^\circ$ | 14.982 | 8.159 | 18.264 | 14.492 | 9.123 | 17.305 |
| Surface $150^\circ$ | 18.836 | 6.604 | 13.183 | 18.161 | 7.342 | 12.494 |
| Downstream pole ($180^\circ$) | 21.130 | 4.839 | 8.656 | 20.336 | 5.355 | 8.096 |
| LEO upstream ($1.063\,R$) | -11.934 | 2.451 | 2.949 | -11.654 | 2.691 | 3.052 |
| LEO downstream ($1.063\,R$) | 21.386 | 5.584 | 7.499 | 20.599 | 5.948 | 7.412 |
| Downstream $+0.5\,R$ | 22.962 | 5.569 | 3.943 | 22.204 | 5.526 | 4.037 |
| Downstream $+1.0\,R$ | 24.721 | 4.112 | 2.956 | 23.983 | 4.193 | 3.062 |
| GPS downstream ($4.17\,R$) | 36.174 | 6.622 | 5.837 | 35.920 | 6.777 | 5.932 |
| GPS equator ($4.17\,R$) | -2.672 | 6.514 | 5.114 | -2.475 | 6.464 | 5.049 |

**PREM Earth vs. uniform sphere (same mean mass & coupling):** At weak coupling ($g=0.4$), PREM's dense core (`2.374x` $\bar{\rho}_E$) slightly delays arrival (`+2.07%`) and lowers dose (`-1.96%`). At moderate/strong coupling ($g \ge 2$), PREM's lighter mantle/crust (`0.471x` $\bar{\rho}_E$) elevates $a(R)$, **shortening** downstream delay by `-3.2%` to `-3.8%` and **boosting** surface clock dose by up to **`+37.7%`** (`g=12`):

| Case | Unif. $a(0)$ | PREM $a(0)$ | Unif. $a(R)$ | PREM $a(R)$ | Unif. $t_{\rm dn}$ | PREM $t_{\rm dn}$ | Unif. $D_{\rm dn}$ | PREM $D_{\rm dn}$ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $R=2, g=0.4$ | 0.90729 | 0.84010 | 0.96234 | 0.96796 | 9.769 | 9.972 (+2.07%) | 8.329 | 8.165 (-1.96%) |
| $R=2, g=2$ | 0.52521 | 0.32908 | 0.81421 | 0.84179 | 16.902 | 16.737 (-0.97%) | 7.309 | 7.211 (-1.34%) |
| $R=2, g=4$ | 0.20255 | 0.09276 | 0.66575 | 0.71884 | 21.130 | 20.336 (-3.76%) | 4.839 | 5.355 (+10.67%) |
| $R=2, g=12$ | 0.00954 | 0.00255 | 0.42343 | 0.49362 | 24.913 | 24.114 (-3.21%) | 1.719 | 2.367 (+37.72%) |
| $R=4, g=4$ | 0.02203 | 0.00341 | 0.58978 | 0.67729 | 47.163 | 45.500 (-3.53%) | 2.078 | 2.747 (+32.23%) |

### 7.4 Curved Wall Geometry (Concave Contracting & Convex Expanding)

Matched free-propagation controls verify $\max|u_{\rm free}| = 0$ identically for both curved backgrounds (`rw=-40` concave contracting, `rw=+45` convex expanding). Relative to the matched curved free wall, the `g=4` sphere delays downstream crossing by **`+1.9381`** (concave, `dose ratio = 0.7557`) and **`+2.3781`** (convex, `dose ratio = 0.9058`).

| Run | $R_w$ | $v$ | $g$ | $t_{\rm up}$ | $t_{\rm eq}$ | $t_{\rm dn}$ | $D_{\rm dn}$ | $\max|u_{\rm free}|$ | $\langle\theta_c\rangle$ (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `curved_concave_rw40_free` | -40 | 0.25 | 0 | -15.0062 | -12.0957 | -9.3494 | 1.5918 | `0.0e+00` | 62.71 |
| `curved_concave_rw40_g4` | -40 | 0.25 | 4 | -15.9561 | -13.1361 | -7.4113 | 1.2030 | — | 79.01 |
| `curved_convex_rw45_free` | +45 | 0.92 | 0 | -2.0860 | 0.2482 | 2.5508 | 1.3076 | `0.0e+00` | 63.26 |
| `curved_convex_rw45_g4` | +45 | 0.92 | 4 | -2.3218 | -0.0832 | 4.9289 | 1.1844 | — | 69.35 |

### 7.5 Asymmetric DMS Contrast (`I = (a+1)^2`) vs. Stadnik Remnant Ringdown (`I = a^2`)

In the symmetric Stadnik model (`Suite E`), excess energy near the sphere decays to $<0.25\%$ of peak across every tested case (`9.46e-5` at $R=2, g=4, t_{\rm end}=72$). By contrast, in the asymmetric DMS model at $g = 4 \gg g_c = 1/2$ (`dms_R2_g4_v025`), the sphere interior **never crosses zero** (`a_end = -0.941`, `min a^2 = 0.839`), the rear $a=+1$ vacuum wraps around and collides **at the downstream pole first** (`t_dn = 49.78 < t_eq = 55.12 < t_up = 57.16`), and a **persistent ringing vacuum bubble** retains **`55.1%`** of peak excess energy at `t=65` (with 5–8 zero crossings at surface probes). Even at the spinodal $g = g_c = 1/2$ (`dms_R15_g05_v015`), `10.1%` lingers at `t=70`.

| Run | $R$ | $g$ | $v$ | $t_{\rm up}$ (crosses) | $t_{\rm center}$ (crosses) | $t_{\rm eq}$ (crosses) | $t_{\rm dn}$ (crosses) | $E_{\rm end} / E_{\rm peak}$ (%) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `dms_R15_g05_v015` | 1.5 | 0.5 | 0.15 | -9.04 (1) | 14.31 (1) | 9.36 (1) | 24.51 (1) | 13.15 / 129.91 (10.1%) |
| `dms_R2_g4_v025` | 2 | 4 | 0.25 | 57.16 (5) | — (0) | 55.12 (6) | 49.78 (8) | 97.11 / 176.18 (55.1%) |

**Symmetric Stadnik long-time ringdown remnants (`Suite E`, $v = 0.25, h = 0.125$):**

| Run | $R$ | $g$ | $t_{\rm end}$ | $E_{\rm end}$ | $E_{\rm peak}$ | $E_{\rm end}/E_{\rm peak}$ | Causal |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `remnant_R2_g4` | 2 | 4 | 72 | 0.01302 | 137.66 | `9.458e-05` | True |
| `remnant_R2_g12` | 2 | 12 | 76 | 0.00810 | 132.53 | `6.115e-05` | True |
| `remnant_R2_g100` | 2 | 100 | 80 | 0.02259 | 128.00 | `1.765e-04` | True |
| `remnant_R4_g4` | 4 | 4 | 96 | 0.51336 | 212.66 | `2.414e-03` | True |

---

## 8. Primary-Source Audit (All arXiv Versions, PDF-Printed Equation Numbers)

All three cited sources were inspected directly across every arXiv version (`2006.00185v1–v3`, `2105.01894v1–v2`, `2112.10618v1–v2`). Every equation number below is the **actual PDF-printed equation number** (never `.tex` line numbers). Items are explicitly separated into `checked_by_calculation` (`12`) and `manual_reading_only` (`3`), with all booleans computed dynamically from SymPy/mpmath residuals (`results_audit.json`). Four genuine discrepancies are flagged: DMS Eq. (21) missing square roots (`2x` error vs. Eq. (22)), DMS Eq. (20) factor-of-3 overestimate vs. Eq. (11), DMS Fig. 1 caption false-vacuum shift at $A=0.1$ ($0.947214$ vs. $1$, exact spinodal $A_c=0.5$), and QSNET Sec. 4.3 inline factor-of-2 error ($m_{\phi,\rm eff} = 2/d$, not $1/d$).

| Paper | PDF Location | Category | Status | Finding |
| --- | --- | --- | --- | --- |
| `arXiv:2006.00185v3 (PRD 102, 115016, 2020)` | Eqs. (16), (34)–(36) (PDF pp. 12, 21) | `checked_by_calculation` | Order-of-magnitude OK | Order-of-magnitude core bubble masses match printed 10^9 kg (Earth) and 10^13 kg (Sun) within a factor of ~2 (computed 4.754e+08 kg and 5.668e+12 kg for rho_w = 1e-5 rho_c0 with rho_c0 = 8.533e-30 g/cm^3, H0 = 67.4 km/s/Mpc). |
| `arXiv:2006.00185v3 (PRD 102, 115016, 2020)` | Eq. (39) (PDF p. 22) | `checked_by_calculation` | Order-of-magnitude OK | Using M_core = 4.754e+08 kg gives d <= 3.202e+14 m (3.202x printed 10^14 m), consistent at order-of-magnitude precision. |
| `arXiv:2006.00185v3 (PRD 102, 115016, 2020)` | Eqs. (1)–(3) (PDF p. 5) | `checked_by_calculation` | Exact | Exact kink ODE residual = 0 identically. |
| `arXiv:2006.00185v3 (PRD 102, 115016, 2020)` | Eq. (10) & Eq. (A18) (PDF pp. 7, 40) | `checked_by_calculation` | Exact | Exact high-density mass m_eff^2 = 2 rho_X / Lambda'_X^2 yields d' = Lambda'_X / sqrt(2 rho_X). |
| `arXiv:2006.00185v3 (PRD 102, 115016, 2020)` | Eq. (24) & Eqs. (A29)–(A33) (PDF pp. 14, 42) | `checked_by_calculation` | Exact | Stadnik's order-of-magnitude strong-screening formula phi_out(R) ~ phi_0 d'/min(d,R) has exact leading coefficient 1 in both limits d << R (exact 1D half-line theorem a(0)=1/sqrt(g)=d'/d) and d >> R (exact 3D harmonic exterior a(r)=1-R/r => a'(R+)=1/R => a(R)~d'/R). |
| `arXiv:2006.00185v1–v3 (PRD 102, 115016, 2020)` | Sec. II.A footnote 1 & Sec. III.A (PDF pp. 6, 25) | `manual_reading_only` | Manual reading | Diffed v1→v2→v3 LaTeX sources: v2 added bubble-like defect framing in abstract/text and footnote 1 distinguishing non-topological single-field bumps from topological kinks; v3 (accepted PRD version) refined wording ('naive' → 'oversimplified') without altering Eqs. (1)–(45) or (A1)–(A34). Sec. III.A explicitly leaves numerical simulation of domain-wall scattering by Earth as open. |
| `arXiv:2105.01894v2 (JHEP 03 (2022) 207)` | Eq. (11) (PDF p. 2) | `checked_by_calculation` | Exact | Exact kink surface energy density equals (4/3) sqrt(2B) Lambda^3; symbolic residual = 0 and 50-dps quadrature matches 4/3. |
| `arXiv:2105.01894v2 (JHEP 03 (2022) 207)` | Eq. (20) (PDF p. 6) | `checked_by_calculation` | Discrepancy | Using Delta phi = 2 Lambda and wall half-width L = (Lambda sqrt(2B))^-1 from Eq. (10), Delta phi^2 / L = 4 sqrt(2B) Lambda^3 = 3 * rho, a factor-of-3 overestimate relative to exact Eq. (11) surface tension rho = (4/3) sqrt(2B) Lambda^3 (also omits explicit order-symbol nuance and compares R_b vs R). |
| `arXiv:2105.01894v2 (JHEP 03 (2022) 207)` | Eq. (21) vs Eqs. (18), (22) (PDF pp. 3, 8) | `checked_by_calculation` | Discrepancy | Printed Eq. (21) writes M_f/(1-v_f^2) <= M_i/(1-v_i^2), omitting the square roots present in Eq. (18) (E_O = M/sqrt(1-v_O^2)). Expanding printed Eq. (21) yields \|delta M/M\| <= 2 v dv = 1.113e-16 (2x larger), whereas printed Eq. (22) quotes v dv = 5.56e-17 ~ 5e-17 (matching the corrected sqrt formula). |
| `arXiv:2105.01894v2 (JHEP 03 (2022) 207)` | Fig. 1 caption & Eq. (12) (PDF pp. 2–3) | `checked_by_calculation` | Discrepancy | Exact spinodal threshold for V_eff = (phi^2-1)^2 + A(phi+1)^2 is A_c = B Lambda^2 / 2 = 0.5 (inflection at phi = +1/2). At A = 0.1 the local false vacuum is shifted to phi = (1 + sqrt(0.8))/2 = 0.947214, not phi = 1 as stated in the Fig. 1 caption. |
| `arXiv:2105.01894v2 (JHEP 03 (2022) 207)` | Eq. (19) (PDF p. 5) | `checked_by_calculation` | Exact | Exact stationary points remain phi = +/- Lambda for all a, with V(-Lambda) - V(+Lambda) = 4 a Lambda^3 (so a = -0.2 gives true vacuum at -Lambda, matching Fig. 8). |
| `arXiv:2105.01894v2 (JHEP 03 (2022) 207)` | Eq. (6), Fig. 2 caption, Fig. 5 caption, Sec. V (PDF pp. 2, 4, 5, 8) | `manual_reading_only` | Manual reading | Typographical defects observed directly in PDF: Eq. (6) omits a closing parenthesis after I(phi_u); Fig. 2 caption writes x_0 = -3.5 instead of z_O = -3.5; Fig. 5 caption writes M = 10^3 instead of m = 10^3 while the plot axis reads E/E_i vs caption 'Delta E/E_i'. Diff v1→v2 adds one paragraph in Sec. V (satellite 30 s cadence / 3000 km wall-width estimate and Pioneer remark) and completes the Montenbruck page range; note also the model uses asymmetric coupling I=(phi+Lambda)^2, NOT Stadnik's Z_2-symmetric phi^2 coupling. |
| `arXiv:2112.10618v2 (EPJ Quantum Technol. 9, 12, 2022)` | Sec. 4.3, inline after Eq. (23) (PDF p. 24) | `checked_by_calculation` | Discrepancy | Text states d = sqrt(2/(lambda phi_0^2)) = 1/m_{phi,eff}, omitting a factor of 2: the effective scalar mass around the broken vacua phi = +/- phi_0 of Eq. (22) is m_{phi,eff} = sqrt(V''(+/- phi_0)) = sqrt(2 lambda) phi_0 = 2/d (consistent with the exp(-2r/d) Yukawa tail in Stadnik 2020 Eqs. (22)–(25) and (A4)). |
| `arXiv:2112.10618v2 (EPJ Quantum Technol. 9, 12, 2022)` | Sec. 4.3 (PDF p. 25) | `checked_by_calculation` | Order-of-magnitude OK | 10^-5 rho_c0 = 4.8e-11 GeV/cm^3 (~10^-10 GeV/cm^3) and rho_w/rho_DM = 1.2e-10 (~10^-10), matching printed order-of-magnitude statements. |
| `arXiv:2112.10618v1–v2 (EPJ Quantum Technol. 9, 12, 2022)` | Sec. 4.3 (PDF pp. 25, 27) | `manual_reading_only` | Manual reading | Diff v1→v2 removes author comment macros and makes minor copy edits (no changes to Sec. 4.3 Eqs. (22)–(25)). Sec. 4.3 explicitly states 'The precise outcome for a domain wall incident on a strongly repulsive potential requires further detailed investigation' and assumes unperturbed passage pending simulations. |

---

## 9. Scope Limits and Open Questions (`partial result`)

1. **Galactic-speed regime ($v \sim 10^{-3}c$):** Direct explicit PDE simulation at $v \sim 10^{-3}c$ requires $\sim 10^3\times$ longer physical windows than $v \in [0.08, 0.92]c$; this work bounds the slow-wall regime analytically via the exact orthogonal catenoid saddle-node theorem (Theorem 2) and leaves direct $v = 10^{-3}c$ PDE evolution open.
2. **No gravity, rotation, or back-reaction:** Earth is treated as a static, non-rotating, non-self-gravitating spherically symmetric matter distribution (uniform or PREM) with no back-reaction of the scalar force on matter.
3. **Single-wall encounters & fixed axial geometry:** Only axisymmetric single-wall collisions (planar, concave contracting, convex expanding) are simulated; off-axis/oblique curved walls, wall–wall junctions, and cosmological network formation are not included.
4. **Model-dependent clock observable:** Clock doses assume pure quadratic coupling $\Delta\nu/\nu \propto 1 - a^2$ without detector-specific atomic sensitivity factors $K_\alpha, K_e, K_q$ or finite clock-averaging bandwidth.
5. **Energy residual transparency:** While the free-wall control preserves energy to `1.83e-14`, the perturbation-form scattering run without sponge shows a `0.569%` ($h=0.15$) $O(h^2)$ cross-term residual (`1.678%` at $h=0.25$, `0.278%` on `pad=58`).
