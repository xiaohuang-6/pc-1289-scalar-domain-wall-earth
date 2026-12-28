# PC-1289: Scattering of a Quadratically Coupled Scalar Domain Wall by Earth

Independent **partial result** toward Physics Commons problem **[PC-001289](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1289)** (*Scattering of a quadratically coupled scalar domain wall by Earth*), building on and resolving the numerical convergence issues flagged in open submission `#10029` (status: `needs-changes`, reviewer `Schuture`).

## Scope

This package proves and certifies:

1. **Theorem 1 (Screening & Boundary-Layer Theory):** Exact closed-form 1D half-line symmetron surface value $a_s(g)$ with $C^1$ continuity at $g=2$, joint asymptotic screening limits ($d'/d, d/R \to 0$ and $d'/R, R/d \to 0$) with explicit $O((d'/R)(R/d))$ exterior remainder for Stadnik Eqs. (24)/(A33), symbolic/50-dps verification of Appendix A Eqs. (A9)–(A10), (A19)–(A20), and (A25)–(A28), and numerical 3D hard-sphere ($g=\infty$) and finite-$g$ static radial profiles.
2. **Theorem 2 (Wetting, Pinch-Off, Bubble Collapse, & DMS Spinodal):** Exact Young–Dupré contact angle $\theta_c = \pi/2$ on a hard sphere for the $\mathbb{Z}_2$-symmetric model, orthogonal catenoid saddle-node pinch-off table $z_{\rm crit}(L/R)$, exact thin-shell spherical bubble collapse time $T_{\rm collapse}/R_0 = \Gamma(1/4)^2 / (4\sqrt{2\pi})$ verified to $<10^{-60}$ against 80-dps quadrature, exact 1D hard-sphere pinning energy $\Delta E_{\rm pin}=\sigma_0=4/3$, and exact asymmetric DMS spinodal $g_c = 1/2$.
3. **Theorem 3 (PREM Earth & Optical-Clock Mapping):** Piecewise-polynomial PREM Earth density verification, recomputation of Stadnik Table I sensitivities ($K'_\gamma, K'_e, K'_N$), and exact SI/natural-unit mapping from dimensionless $(R, g)$ to $(d, \Lambda'_X)$.
4. **Theorem 4 (Primary-Source Audit Across All ArXiv Versions):** Directly verified PDF-printed equation numbers, version diffs (`2006.00185v1–v3`, `2105.01894v1–v2`, `2112.10618v1–v2`), and explicit split between `checked_by_calculation` and `manual_reading_only` items (flagging 4 verified discrepancies).
5. **ISO C++17 Axisymmetric PDE Campaign (`solver_pc1289.cpp`):** Background-subtracted conservative cylindrical finite-volume solver (Verlet & Yoshida-4, 8×8/16×16 subcell, PREM Earth, concave/convex curved walls, asymmetric DMS contrast) with 5 suites covering full 6-row grid convergence down to $h=0.0667$ ($h=0.05$ for `R=2, g=4, v=0.25`) with Richardson/GCI error estimates, energy/causality/box/stepper controls, multi-axis $(g, v, R)$ scans, PREM vs. uniform comparison, curved walls, DMS persistent-bubble contrast, and long-time ringdown remnants.

**Explicit limits (`partial result`):** Direct time-dependent PDE runs cover mildly relativistic to relativistic speeds $v \in [0.08, 0.92]\,c$ (not direct simulation at Galactic $v \sim 10^{-3}\,c$; the orthogonal catenoid saddle-node family is presented strictly as a static hard-sphere analogy, not a dynamical bound), treat a non-rotating, non-self-gravitating sphere without back-reaction on Earth's matter, and do not model cosmological defect-network formation or stochastic wall ensembles.

## Files

| File | Description |
| --- | --- |
| `proof.md` | Full proofs, convergence tables, parameter/PREM/geometry/DMS/remnant tables, primary-source audit, and scope limits |
| `solver_pc1289.cpp` | Standalone ISO C++17 axisymmetric nonlinear scalar-field PDE solver (OpenMP + deterministic sequential) |
| `certify_theorems.py` | 80-dps Arb/mpmath/SymPy exact analytical certificates and PREM mapping generator |
| `audit_sources.py` | Primary-source verification script (split `checked_by_calculation` vs. `manual_reading_only`) |
| `run_campaign.py` | Full 5-suite C++17 PDE campaign driver with Richardson/GCI analysis |
| `run_rev1_checks.py` | Rev-1 driver for equal-window PREM/coupling comparisons and `t=120` sign-aware DMS contours |
| `verify.sh`, `verify.py` | Deterministic end-to-end verification harness (refuses `python3 -O` / `PYTHONOPTIMIZE`, checks `manifest.json`, live C++17 replay, Rev-1 invariants, emits `SUMMARY_JSON`) |
| `tamper_test.py` | 29-test adversarial tamper suite verifying exact error rejections |
| `build_trace.py` | Redacted `pc-trace/1` trajectory exporter |
| `results_certs.json` | Certified analytical, static DMS, catenoid ($L/R=6$ included), and PREM Earth outputs |
| `results_audit.json` | Primary-source verification and errata audit outputs |
| `results_pde.json` | Complete 5-suite C++17 PDE campaign outputs |
| `results_rev1.json` | Rev-1 equal-window PREM/coupling checks and extended sign-aware DMS contour outputs |
| `check_output.txt` | Captured deterministic output of `bash verify.sh` |
| `summary.json` | Canonical `SUMMARY_JSON` record |
| `manifest.json` | SHA-256 and byte-size manifest (`pc-manifest/1`) |
| `trace/events.jsonl` | Redacted `pc-trace/1` session trajectory |
| `log.md` | Chronological engineering and debugging log |
| `LICENSE` | Dual license: `Apache-2.0` (code) and `CC-BY-4.0` (text/data) |

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -B tamper_test.py
```

`verify.sh` refuses `python3 -O`, verifies `manifest.json` SHA-256 digests, re-derives analytical and audit invariants in SymPy/Arb/mpmath, recomputes Richardson/GCI convergence from raw PDE runs, compiles and executes two live deterministic single-thread C++17 PDE checks (exact `g=0` free wall and `R=2, g=4, v=0.25, h=0.25` replay), and emits `SUMMARY_JSON`.

To regenerate the upstream JSON artifacts from scratch:

```bash
g++ -std=c++17 -O3 -Wall -Wextra -ffp-contract=off -fopenmp solver_pc1289.cpp -o solver_omp
python3 -B certify_theorems.py
python3 -B audit_sources.py
python3 -B run_campaign.py ./solver_omp results_pde.json 32
```

## Licensing

Code is licensed under **Apache-2.0**; text, tables, and data are licensed under **CC-BY-4.0**. See [LICENSE](LICENSE).

## Contributor

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | xiaohuang-6 | solver
