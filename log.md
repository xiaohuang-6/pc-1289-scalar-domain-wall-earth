# PC-1289 Engineering and Verification Log

Chronological record of actions, checks, bugs caught, and fixes during the development of this independent **partial result** for Physics Commons **PC-001289** (*Scattering of a quadratically coupled scalar domain wall by Earth*).

## 1. Initial Setup, Live Card, and Prior-Submission Check
- Fetched live `commons_founding.json` and confirmed `PC-001289` (`status=open`, `accepted_count=0`, `verification=expert`, three cited sources: `arXiv:2006.00185`, `arXiv:2105.01894`, and `doi:10.1140/epjqt/s40507-022-00130-5` = `arXiv:2112.10618`).
- Searched `OpenRSI-Foundation/physics-commons` (`--state all`) and located the sole prior submission: open issue `#10029` (`needs-changes`, reviewer `Schuture`).
- Recorded `#10029` reviewer findings: (1) coarse grid under-resolution (`g=0.4, 4, 12` at `R=2, v=0.25` shifted toward ~`9.9, 21.5, 25.3` rather than `9.4, 19.8, 23.2`); (2) `R=4, g=4, v=0.25` downstream crossing near `48.5` rather than `42.94`, beyond `#10029`'s `t_end=45`.

## 2. Primary-Source Inspection (All arXiv Versions + PDFs)
- Downloaded and inspected LaTeX sources and PDFs for all versions: `2006.00185v1–v3`, `2105.01894v1–v2`, and `2112.10618v1–v2`.
- Visually inspected every PDF page to record actual **PDF printed equation numbers** (never `.tex` line numbers):
  - Stadnik `2006.00185v3`: Eqs. (1)–(45) and Appendix A Eqs. (A1)–(A34).
  - DMS `2105.01894v2`: Eqs. (1)–(22), plus Fig. 1, Fig. 2, and Fig. 5 captions.
  - QSNET `2112.10618v2`: Eqs. (1)–(46), focusing on Sec. 4.3 Eqs. (22)–(25).
- Diffed all version pairs (`v1→v2→v3` for Stadnik; `v1→v2` for DMS and QSNET).

## 3. Analytical & Audit Bugs Caught and Fixed
- **`audit_sources.py` symbolic differentiation bug:** Initially passed `phi0*tanh(x/d)` to `diff`; fixed by introducing a separate symbol `p_sym`.
- **`audit_sources.py` Eq. (11) & prose precision bug:** Initial run left `Integral(sech(u)**4)` unevaluated (`is_exact: false`) and had inaccurate prose magnitudes (`4.7e9` vs `4.754e8 kg`, `5.6e13` vs `5.668e12 kg`, `3.2e13` vs `3.202e14 m`). Fixed via substitution $w = \tanh u$ plus 50-dps `mp.quad` verification and programmatic prose formatting from computed variables (`checked_by_calculation=12`, `manual_reading_only=3`, 4 discrepancies flagged).
- **`certify_theorems.py` SymPy asymptotic check:** `lim_small_d` failed `AssertionError` because `cosh(2R/d) * exp(-2R/d)` was not simplified automatically; fixed by replacing `sinh(2R/d)` and `cosh(2R/d)` with `exp(2R/d)/2`. Increased `shoot_hard_sphere` grid to `N=2400` and `find_g_at_center` bracket upper bound to `hi=2000.0`.
- **`LICENSE`:** Replaced an initial garbled draft with a clean SPDX `Apache-2.0` (code) and `CC-BY-4.0` (text/data) notice.
- **`build_trace.py`:** Updated parser to capture actual Antigravity `PLANNER_RESPONSE.tool_calls` and `GENERIC` tool-result records (including `exit_code` and `step_index`) while excluding `thinking` and redacting paths, usernames, hostnames, emails, and tokens.

## 4. C++17 PDE Solver (`solver_pc1289.cpp`) Bugs Caught and Fixed
- **Smoke-test `t_end` override bug:** `t_end_override` defaulted to `-1.0`, which shadowed `t_start=-32.0`; replaced with explicit `bool has_t_end`.
- **Compiler warnings:** Removed unused variable `ri` and added `-Wno-unknown-pragmas` for the deterministic sequential build.
- **Pinch-off detector:** Upgraded from a local threshold check to an enclosing negative-field semicircle requirement combined with `far_wall_z > R + 2`, plus logging of `static_2d_residual`, `t_pinch_last`, and `E_excess_ball_peak`.
- **Curved-wall turnaround:** Discovered that a convex expanding wall with `R_w=10, v=0.25` turns around at $R_{\max} = R_w\sqrt{\gamma_0} = 10.16$ before hitting the sphere; added `wall_rw < 0` (concave contracting spherical wall) and verified bubble trajectories numerically (`wall_rw=-40, v=0.25` and `wall_rw=+45, v=0.92`).
- **Curved-wall 1D background CFL bug (caught in pre-run code audit):** `cw_dr = min(0.02, h/4)` is smaller than the outer 2D step `dt = 0.35*h` (ratio `2.19 > 1` at `h=0.125`), which would destabilize the 1D spherical wave equation; fixed by substepping `step_curved_bg` at `dt_sub <= 0.4 * cw_dr` with a preallocated `cw_acc` buffer.
- **Causality padding:** Increased `scan_R_6` padding to `78` so `2*(pad - sponge_w) >= t_end - (-R/v)` holds strictly.
- **Manifest circularity avoided in `run_gate.sbatch`:** Bootstrapped `summary.json` with the exact final `manifest_files_ok` count, wrote `manifest.json` excluding only `manifest.json` and `check_output.txt`, and then ran the deterministic `verify.sh` double-run with `manifest.json` active so `check_output.txt` matches fresh remote `clean-clone` replays byte-for-byte.
- **Additional live SymPy check in `verify.py`:** Added live verification of the DMS Fig. 1 spinodal threshold ($A_c = 1/2$).

## 5. Compute Execution & Verification (Slurm CPU)
- **Audit upgrade:** Replaced the last static boolean in `audit_sources.py` with dynamic SymPy verification of the exact `1` leading coefficients in both `d << R` and `d >> R` limits.
- **Slurm job `64027525` (`shared_interactive`, 64 cores):** Compiled both `solver_omp` and `solver_seq` with zero warnings (`COMPILE_OK`). Caught `t_col_quad` endpoint-singularity precision loss (`6.74e-43` vs threshold `1e-60`) in `certify_theorem2()`; fixed analytically via substitution $u = 1 - s^2$ (exact error `0.0` at 80 dps).
- **Slurm job `64027567` (`shared_interactive`, 64 cores):** Passed `t_col_quad` (`0.0` error) and caught SymPy branch assertion `(-cos(alpha) + Abs(cos(alpha)))*sin(alpha)` for the orthogonal catenoid radius; fixed for $\alpha \in (0, \pi/2)$ where $\cos\alpha > 0$.
- **Slurm job `64027652` (`interactive`, 128 OpenMP threads, 4m17s, exit 0):** Completed `certify_theorems.py` (`results_certs.json`), `audit_sources.py` (`results_audit.json`: `checked_by_calculation=12, manual_reading_only=3`), and all 5 suites of `run_campaign.py` (`results_pde.json`, 1.41 MB, 83 PDE runs).
- **Post-run physics & verifier audit:**
  - Verified weak-coupling clock-dose broadening peak (`D_dn = 8.3287 > D_free(0.25) = 7.7460` at `g=0.4`, `+7.52%`, strictly decreasing for `g >= 0.4`); updated `verify.py` assertion accordingly instead of assuming global monotonicity.
  - Verified `energy_no_sponge` relative drift (`5.69e-3` at `h=0.15, pad=42`) scales as $O(h^2)$ (`1.68%` at `h=0.25`, `0.57%` at `h=0.15`, `0.28%` at `h=0.15, pad=58`) and documented it explicitly alongside machine-precision free-wall drift (`1.83e-14`); updated `verify.py` threshold to `< 1e-2` and fixed the `prem_R2_g4.0` lookup label.
  - Confirmed Suite A Richardson/GCI settles all four `#10029` reviewer benchmarks to `<0.2%` (`9.8525`, `21.4519`, `25.3053`, `48.4124`, GCI `0.185%`–`1.308%`), and confirmed asymmetric DMS `g=4` forms a persistent ringing bubble (`55.1%` retained at `t=65`) vs. symmetric Stadnik ringdown (`9.46e-5` at `t=72`).
- **Slurm job `64028018` (`debug`, 13s):** Flagged `THM1_HS_R2_BAD` because `verify.py` had `< 1e-11` / `< 1e-6` while the float64 non-uniform FD BVP floor is `1.113e-10` ($\sim \varepsilon_{\rm mach}/\Delta r^2$) and the 40-dps forward ODE check over $\Delta r=2$ amplifies $O(\Delta r^2)$ by $e^{4}\approx 55$ to `2.834e-06`. Updated `verify.py` thresholds to `< 1e-9` and `< 1e-5` with explicit comments.
- **Slurm job `64028162` (`debug`, 10s):** Passed `THM1_HS_R2` and caught `mp.mpf` failing to parse Arb ball string `"[1.3110... +/- 4.45e-30]"`; switched to `flint.arb(...)` in `verify.py`.
- **Final gates:** Re-running Slurm CPU `run_gate.sbatch` double-run, `manifest.json`, 22/22 tamper suite, leak/pyc check, and fresh remote `clean-clone` replay.

## 6. Revision 1 (Addressing Reviewer `#10984` Points 1–3)
- **Point 1 (static analogy & `L/R=6` catenoid):** Re-framed Galactic-speed ($v \sim 10^{-3}c$) discussion strictly as a static analogy (not a dynamical bound). Added exact `L/R = 6.0` row (`z_crit/R = 2.067141`, `alpha_crit = 28.900995°`, `theta_crit = 151.099005°`) to `certify_theorems.py` matching `solver_pc1289.cpp`'s actual `r_far = 12.0` probe radius at `R=2`. Fixed stale `R + 0.25*h` comment in `solver_pc1289.cpp` to `R + 0.15`. Reported `theta(R+0.15) = 132.94°` ($\alpha = 47.06^\circ$) when `far_z/R` crosses `2.067141` (`t=33.97`, `cang=85.90°`), and corrected the angular-speed ratio (`110°→149.27°` `1.281 deg/t` vs. `149.27°→168.0°` `5.516 deg/t`, `4.30x`, separating angular acceleration from any evidence of detachment, `pinch_off_detected=False`).
- **Point 2 (PREM `g=2`, delay denominator, equal windows, sampled `g=0.4` max):** Added `run_rev1_checks.py` and executed on Slurm CPU (`64064688`, 128 threads): re-ran uniform `R=2, g=0.4, 2, 4, 12` at exact PREM-matching `t=[-32, 52], pad=48, h=0.10` (and angular/altitude table at `g=4`), and re-ran all 9 `coupling_g` points at equal `t=[-32, 56], pad=50, h=0.10`. Explicitly reported PREM lowers downstream dose at both `g=0.4` (`-1.96%`) and `g=2` (`-1.30%`), switched delay percentage denominator to `t_dn_unif - R/v` (`+11.43%, -1.85%, -6.05%, -4.73%, -5.34%`), documented per-speed windows, and qualified `g=0.4` (`8.3287`) as the largest value in the sampled scan.
- **Point 3 (DMS sign-aware contours through `t=120` & static equilibria):** Added exact 1D static spherical DMS solutions (`R=2, g=4`: `a(0)=-0.944558, a(R)=-0.034056, r_0=2.020884, E_ball=94.960994`; `R=1.5, g=0.5`: `a(0)=+0.777006, a(R)=+0.910538, E_ball=13.129342`) to `certify_theorems.py`. Added opt-in `--dump_sign_contour` diagnostics to `solver_pc1289.cpp` and ran `dms_R2_g4_v025_t120` (`h=0.125`, `pad=72`, strictly causal), `dms_R2_g4_v025_t120_h010` (`h=0.10`, `pad=72`), and spinodal control `dms_R15_g05_v015_sign` (`t=70`). Confirmed single closed `a=0` contour loop across all 37 rays (`r_0` in `[1.848, 2.240]` at `h=0.125`) with `core_09R_max_a <= -0.1172` and `max_shell_min_a >= +0.9922` (`+0.9990` at `t=120`, `E_ball=96.3269` approaching static `94.9610`) on `17/17` consecutive snapshots from `t=56.01` to `t=120.00` (`9/9` from `t=60.01` to `120.00` at `h=0.10`).
- **Verification upgrades:** Extended `verify.py` and `tamper_test.py` (`27/27` including `PYTHONOPTIMIZE=1`, `results_rev1.json`, equal-window, DMS core, and `L/R=6` catenoid checks). Re-running Slurm CPU gate + fresh remote `clean-clone` replay.
