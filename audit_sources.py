#!/usr/bin/env python3
"""Primary-source quantitative & editorial audit for all three PC-1289 papers.

Splits every item explicitly into `checked_by_calculation` vs `manual_reading_only`.
All booleans are computed from actual residuals (never hardcoded True).
"""
import json
import sys
from pathlib import Path

assert __debug__ and sys.flags.optimize == 0, "Refusing python -O optimized mode"

import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def audit_2006_00185v3():
    """Stadnik, PRD 102, 115016 (2020), arXiv:2006.00185v1/v2/v3 (PDF printed eq numbers)."""
    items = []
    # 1. Eq. (16) & Eq. (35)-(36) bubble core masses
    c_SI = mp.mpf("299792458")
    G_N = mp.mpf("6.67430e-11")
    H0 = mp.mpf("67.4e3") / mp.mpf("3.085677581e22")  # s^-1
    rho_c0_kgm3 = 3 * H0**2 / (8 * mp.pi * G_N)
    rho_w_kgm3 = mp.mpf("1e-5") * rho_c0_kgm3
    R_E = mp.mpf("6.371e6")
    R_S = mp.mpf("6.957e8")
    # Eq. (16): phi0^2 ~ rho_walls * d / (N_walls * H)  (in SI: E_inside = phi0^2/d^2 * c^2? Check dimensions!)
    # In natural units, M_core ~ phi0^2 * R^2 / min(d, R) = rho_w * d * R^2 / (H * min(d, R)) = (rho_w/H) * R^2 * max(1, d/R)
    # Restoring c: H/c = 1/l_H, so M_core = rho_w * l_H * R^2 * max(1, d/R)
    l_H = c_SI / H0
    M_core_E = rho_w_kgm3 * l_H * R_E**2
    M_core_S = rho_w_kgm3 * l_H * R_S**2
    ratio_E = M_core_E / mp.mpf("1e9")
    ratio_S = M_core_S / mp.mpf("1e13")
    rho_c0_gcm3_val = float(f"{float(rho_c0_kgm3 / 1000):.4e}")
    M_core_E_val = float(f"{float(M_core_E):.4e}")
    M_core_S_val = float(f"{float(M_core_S):.4e}")
    items.append({
        "paper": "arXiv:2006.00185v3 (PRD 102, 115016, 2020)",
        "location": "Eqs. (16), (34)–(36) (PDF pp. 12, 21)",
        "category": "checked_by_calculation",
        "kind": "order_of_magnitude_check",
        "computed": {
            "rho_c0_gcm3": rho_c0_gcm3_val,
            "l_H_m": float(f"{float(l_H):.4e}"),
            "M_core_Earth_kg_d_le_RE": M_core_E_val,
            "M_core_Sun_kg_d_le_RS": M_core_S_val,
            "ratio_to_1e9kg_Earth": float(round(ratio_E, 3)),
            "ratio_to_1e13kg_Sun": float(round(ratio_S, 3)),
        },
        "residual_within_factor_10": bool(0.1 <= ratio_E <= 10.0 and 0.1 <= ratio_S <= 10.0),
        "finding": (
            f"Order-of-magnitude core bubble masses match printed 10^9 kg (Earth) and 10^13 kg (Sun) within a factor of ~2 "
            f"(computed {M_core_E_val:.3e} kg and {M_core_S_val:.3e} kg for rho_w = 1e-5 rho_c0 with "
            f"rho_c0 = {rho_c0_gcm3_val:.3e} g/cm^3, H0 = 67.4 km/s/Mpc)."
        ),
    })

    # 2. Eq. (39): LAGEOS/LLR bound M_dark < 4e-9 M_Earth -> d <= 10^14 m
    M_E_kg = mp.mpf("5.9722e24")
    d_bound_39 = R_E * (mp.mpf("4e-9") * M_E_kg) / M_core_E
    d_bound_39_val = float(f"{float(d_bound_39):.4e}")
    d_bound_ratio = float(round(d_bound_39 / mp.mpf("1e14"), 3))
    items.append({
        "paper": "arXiv:2006.00185v3 (PRD 102, 115016, 2020)",
        "location": "Eq. (39) (PDF p. 22)",
        "category": "checked_by_calculation",
        "kind": "order_of_magnitude_check",
        "computed": {"d_bound_m": d_bound_39_val, "printed_m": 1e14, "ratio": d_bound_ratio},
        "residual_within_factor_10": bool(0.1 <= d_bound_ratio <= 10.0),
        "finding": (
            f"Using M_core = {M_core_E_val:.3e} kg gives d <= {d_bound_39_val:.3e} m "
            f"({d_bound_ratio:.3f}x printed 10^14 m), consistent at order-of-magnitude precision."
        ),
    })

    # 3. Eq. (2)-(3): Kink profile & thickness verification in SymPy
    x, d, phi0, lam, p_sym = sp.symbols("x d phi0 lam p_sym", positive=True)
    phi = phi0 * sp.tanh(x / d)
    V = lam / 4 * (p_sym**2 - phi0**2) ** 2
    Vp = sp.diff(V, p_sym).subs({p_sym: phi, lam: 2 / (d**2 * phi0**2)})
    res_kink = sp.simplify(sp.diff(phi, x, 2) - Vp)
    items.append({
        "paper": "arXiv:2006.00185v3 (PRD 102, 115016, 2020)",
        "location": "Eqs. (1)–(3) (PDF p. 5)",
        "category": "checked_by_calculation",
        "kind": "non_erratum_exact",
        "computed": {"eom_residual": str(res_kink)},
        "is_exact": bool(res_kink == 0),
        "finding": "Exact kink ODE residual = 0 identically.",
    })

    # 4. Eq. (10): dense-region attenuation length d' = Lambda'_X / sqrt(2 rho_X)
    LamX, rhoX = sp.symbols("LamX rhoX", positive=True)
    m_eff_sq = sp.diff(rhoX * x**2 / LamX**2, x, 2)
    dp_exact = sp.simplify(1 / sp.sqrt(m_eff_sq))
    items.append({
        "paper": "arXiv:2006.00185v3 (PRD 102, 115016, 2020)",
        "location": "Eq. (10) & Eq. (A18) (PDF pp. 7, 40)",
        "category": "checked_by_calculation",
        "kind": "non_erratum_exact",
        "computed": {"d_prime_expr": str(dp_exact)},
        "is_exact": bool(sp.simplify(dp_exact - LamX / sp.sqrt(2 * rhoX)) == 0),
        "finding": "Exact high-density mass m_eff^2 = 2 rho_X / Lambda'_X^2 yields d' = Lambda'_X / sqrt(2 rho_X).",
    })

    # 5. Eq. (24) & (A29)-(A33): strong-screening surface coefficient check (vs our exact 1D/3D theorem)
    a_s, g_s, r_s, R_s = sp.symbols("a_s g_s r_s R_s", positive=True)
    c_1d = sp.simplify(sp.solve(sp.Eq(a_s**4 + (g_s - 2) * a_s**2, (1 - a_s**2) ** 2), a_s)[0] * sp.sqrt(g_s))
    a_ext = 1 - R_s / r_s
    c_3d = sp.simplify(sp.diff(a_ext, r_s).subs(r_s, R_s) * R_s)
    items.append({
        "paper": "arXiv:2006.00185v3 (PRD 102, 115016, 2020)",
        "location": "Eq. (24) & Eqs. (A29)–(A33) (PDF pp. 14, 42)",
        "category": "checked_by_calculation",
        "kind": "precision_refinement",
        "computed": {"exact_1d_coeff_d_ll_R": float(c_1d), "exact_3d_coeff_d_gg_R": float(c_3d), "stadnik_printed_symbol": "sim (O(1))"},
        "is_exact": bool(c_1d == 1 and c_3d == 1),
        "finding": "Stadnik's order-of-magnitude strong-screening formula phi_out(R) ~ phi_0 d'/min(d,R) has exact leading coefficient 1 in both limits d << R (exact 1D half-line theorem a(0)=1/sqrt(g)=d'/d) and d >> R (exact 3D harmonic exterior a(r)=1-R/r => a'(R+)=1/R => a(R)~d'/R).",
    })

    # 6. Manual reading note on version diffs v1 -> v2 -> v3
    items.append({
        "paper": "arXiv:2006.00185v1–v3 (PRD 102, 115016, 2020)",
        "location": "Sec. II.A footnote 1 & Sec. III.A (PDF pp. 6, 25)",
        "category": "manual_reading_only",
        "kind": "version_audit",
        "finding": "Diffed v1→v2→v3 LaTeX sources: v2 added bubble-like defect framing in abstract/text and footnote 1 distinguishing non-topological single-field bumps from topological kinks; v3 (accepted PRD version) refined wording ('naive' → 'oversimplified') without altering Eqs. (1)–(45) or (A1)–(A34). Sec. III.A explicitly leaves numerical simulation of domain-wall scattering by Earth as open.",
    })
    return items


def audit_2105_01894v2():
    """Dai, Minic, Stojkovic, JHEP 03 (2022) 207, arXiv:2105.01894v1/v2 (PDF printed eq numbers)."""
    items = []
    B, Lam, z, u, v, dv, a_sym, A_sym = sp.symbols("B Lam z u v dv a_sym A_sym", real=True)
    Bp, Lamp = sp.symbols("Bp Lamp", positive=True)

    # 1. Eq. (11): rho = 4/3 sqrt(2B) Lam^3 -> exact check via substitution w = tanh(u), int_{-1}^{1} (1-w^2) dw = 4/3
    w_sub = sp.symbols("w_sub", real=True)
    sech4_int = sp.integrate(1 - w_sub**2, (w_sub, -1, 1))
    rho_exact = sp.simplify(2 * Bp * Lamp**4 * sech4_int / (Lamp * sp.sqrt(2 * Bp)))
    rho_printed = sp.Rational(4, 3) * sp.sqrt(2 * Bp) * Lamp**3
    quad_sech4_err = abs(mp.quad(lambda t: mp.sech(t) ** 4, [-mp.inf, mp.inf]) - mp.mpf(4) / 3)
    items.append({
        "paper": "arXiv:2105.01894v2 (JHEP 03 (2022) 207)",
        "location": "Eq. (11) (PDF p. 2)",
        "category": "checked_by_calculation",
        "kind": "non_erratum_exact",
        "computed": {
            "residual": str(sp.simplify(rho_exact - rho_printed)),
            "sech4_quad_err_50dps": mp.nstr(quad_sech4_err, 6),
        },
        "is_exact": bool(sp.simplify(rho_exact - rho_printed) == 0 and quad_sech4_err < mp.mpf("1e-40")),
        "finding": "Exact kink surface energy density equals (4/3) sqrt(2B) Lambda^3; symbolic residual = 0 and 50-dps quadrature matches 4/3.",
    })

    # 2. Eq. (20) (PDF p. 6): 4 pi Rb^2 (Delta phi^2 / L) <= 4/3 pi R^3 Delta V
    # For Eq. (10), Delta phi = 2 Lam, L = 1 / (Lam sqrt(2B))
    dphi = 2 * Lamp
    L_w = 1 / (Lamp * sp.sqrt(2 * Bp))
    printed_sigma = sp.simplify(dphi**2 / L_w)
    ratio_sigma = sp.simplify(printed_sigma / rho_printed)
    items.append({
        "paper": "arXiv:2105.01894v2 (JHEP 03 (2022) 207)",
        "location": "Eq. (20) (PDF p. 6)",
        "category": "checked_by_calculation",
        "kind": "erratum_factor",
        "computed": {"printed_Delta_phi2_over_L_over_exact_rho": float(ratio_sigma)},
        "has_discrepancy": bool(ratio_sigma != 1),
        "finding": "Using Delta phi = 2 Lambda and wall half-width L = (Lambda sqrt(2B))^-1 from Eq. (10), Delta phi^2 / L = 4 sqrt(2B) Lambda^3 = 3 * rho, a factor-of-3 overestimate relative to exact Eq. (11) surface tension rho = (4/3) sqrt(2B) Lambda^3 (also omits explicit order-symbol nuance and compares R_b vs R).",
    })

    # 3. Eq. (21) vs Eq. (18) & Eq. (22) (PDF pp. 3, 8): missing square root!
    c_SI = mp.mpf("299792458")
    vv = mp.mpf("1e4") / c_SI
    dvv = mp.mpf("5e-4") / c_SI
    # Correct: Mf/sqrt(1-vf^2) <= Mi/sqrt(1-vi^2) => |dM/M| <= v*dv
    # Printed Eq. (21): Mf/(1-vf^2) <= Mi/(1-vi^2) => |dM/M| <= 2*v*dv
    ser_correct = sp.series(1 / sp.sqrt(1 - v**2), v, 0, 4).removeO()
    ser_printed = sp.series(1 / (1 - v**2), v, 0, 4).removeO()
    coeff_ratio = sp.simplify(ser_printed.coeff(v, 2) / ser_correct.coeff(v, 2))
    items.append({
        "paper": "arXiv:2105.01894v2 (JHEP 03 (2022) 207)",
        "location": "Eq. (21) vs Eqs. (18), (22) (PDF pp. 3, 8)",
        "category": "checked_by_calculation",
        "kind": "erratum_missing_sqrt",
        "computed": {
            "v2_coeff_ratio_printed_over_exact": int(coeff_ratio),
            "exact_v_dv": float(f"{float(vv * dvv):.6e}"),
            "printed_eq21_2_v_dv": float(f"{float(2 * vv * dvv):.6e}"),
        },
        "has_discrepancy": bool(coeff_ratio != 1),
        "finding": "Printed Eq. (21) writes M_f/(1-v_f^2) <= M_i/(1-v_i^2), omitting the square roots present in Eq. (18) (E_O = M/sqrt(1-v_O^2)). Expanding printed Eq. (21) yields |delta M/M| <= 2 v dv = 1.113e-16 (2x larger), whereas printed Eq. (22) quotes v dv = 5.56e-17 ~ 5e-17 (matching the corrected sqrt formula).",
    })

    # 4. Fig. 1 caption spinodal check (PDF p. 3): V = (phi^2 - 1)^2 + A (phi + 1)^2
    phi = sp.symbols("phi", real=True)
    Veff = (phi**2 - 1) ** 2 + A_sym * (phi + 1) ** 2
    fac = sp.factor(sp.diff(Veff, phi))
    # (phi+1)*(4*phi^2 - 4*phi + 2*A) -> discriminant = 16 - 32*A -> spinodal at A = 1/2
    A_crit = sp.solve(sp.discriminant(4 * phi**2 - 4 * phi + 2 * A_sym, phi), A_sym)[0]
    phi_fv_01 = float(mp.mpf(1) / 2 + mp.sqrt(mp.mpf("0.8")) / 2)
    items.append({
        "paper": "arXiv:2105.01894v2 (JHEP 03 (2022) 207)",
        "location": "Fig. 1 caption & Eq. (12) (PDF pp. 2–3)",
        "category": "checked_by_calculation",
        "kind": "precision_erratum",
        "computed": {"dVeff_factored": str(fac), "exact_spinodal_A_c": str(A_crit), "phi_false_vac_at_A01": round(phi_fv_01, 6)},
        "has_discrepancy": bool(phi_fv_01 != 1.0),
        "finding": "Exact spinodal threshold for V_eff = (phi^2-1)^2 + A(phi+1)^2 is A_c = B Lambda^2 / 2 = 0.5 (inflection at phi = +1/2). At A = 0.1 the local false vacuum is shifted to phi = (1 + sqrt(0.8))/2 = 0.947214, not phi = 1 as stated in the Fig. 1 caption.",
    })

    # 5. Eq. (19) vacuum difference check (PDF p. 5)
    V19 = Bp * (phi**2 - Lamp**2) ** 2 + a_sym * (phi**3 - 3 * Lamp**2 * phi - 2 * Lamp**3)
    dV19 = sp.factor(sp.diff(V19, phi))
    delta_V = sp.simplify(V19.subs(phi, -Lamp) - V19.subs(phi, Lamp))
    items.append({
        "paper": "arXiv:2105.01894v2 (JHEP 03 (2022) 207)",
        "location": "Eq. (19) (PDF p. 5)",
        "category": "checked_by_calculation",
        "kind": "non_erratum_exact",
        "computed": {"dV_at_pm_Lam": [str(sp.simplify(dV19.subs(phi, Lamp))), str(sp.simplify(dV19.subs(phi, -Lamp)))], "V_minus_minus_V_plus": str(delta_V)},
        "is_exact": bool(delta_V == 4 * a_sym * Lamp**3),
        "finding": "Exact stationary points remain phi = +/- Lambda for all a, with V(-Lambda) - V(+Lambda) = 4 a Lambda^3 (so a = -0.2 gives true vacuum at -Lambda, matching Fig. 8).",
    })

    # 6. Manual-reading typographical items & v1->v2 diff
    items.append({
        "paper": "arXiv:2105.01894v2 (JHEP 03 (2022) 207)",
        "location": "Eq. (6), Fig. 2 caption, Fig. 5 caption, Sec. V (PDF pp. 2, 4, 5, 8)",
        "category": "manual_reading_only",
        "kind": "editorial_typos_and_version_diff",
        "finding": "Typographical defects observed directly in PDF: Eq. (6) omits a closing parenthesis after I(phi_u); Fig. 2 caption writes x_0 = -3.5 instead of z_O = -3.5; Fig. 5 caption writes M = 10^3 instead of m = 10^3 while the plot axis reads E/E_i vs caption 'Delta E/E_i'. Diff v1→v2 adds one paragraph in Sec. V (satellite 30 s cadence / 3000 km wall-width estimate and Pioneer remark) and completes the Montenbruck page range; note also the model uses asymmetric coupling I=(phi+Lambda)^2, NOT Stadnik's Z_2-symmetric phi^2 coupling.",
    })
    return items


def audit_2112_10618v2():
    """Barontini et al. (QSNET), EPJ Quantum Technol. 9, 12 (2022), arXiv:2112.10618v1/v2."""
    items = []
    phi, phi0, lam = sp.symbols("phi phi0 lam", positive=True)
    V = lam / 4 * (phi**2 - phi0**2) ** 2
    m_eff_broken = sp.simplify(sp.sqrt(sp.diff(V, phi, 2).subs(phi, phi0)))
    d_def = sp.sqrt(2 / (lam * phi0**2))
    prod = sp.simplify(m_eff_broken * d_def)
    items.append({
        "paper": "arXiv:2112.10618v2 (EPJ Quantum Technol. 9, 12, 2022)",
        "location": "Sec. 4.3, inline after Eq. (23) (PDF p. 24)",
        "category": "checked_by_calculation",
        "kind": "erratum_factor_of_2",
        "computed": {"m_eff_broken_times_d": str(prod), "printed_m_eff_times_d": 1},
        "has_discrepancy": bool(prod != 1),
        "finding": "Text states d = sqrt(2/(lambda phi_0^2)) = 1/m_{phi,eff}, omitting a factor of 2: the effective scalar mass around the broken vacua phi = +/- phi_0 of Eq. (22) is m_{phi,eff} = sqrt(V''(+/- phi_0)) = sqrt(2 lambda) phi_0 = 2/d (consistent with the exp(-2r/d) Yukawa tail in Stadnik 2020 Eqs. (22)–(25) and (A4)).",
    })

    # Check rho_walls <= 1e-5 rho_c0 ~ 1e-10 GeV/cm^3 (PDF p. 25)
    # Critical density rho_c0 ~ 4.78e-6 GeV/cm^3 (h=0.674) => 1e-5 rho_c0 ~ 4.8e-11 GeV/cm^3 ~ 1e-10 GeV/cm^3
    rho_c0_GeVcm3 = mp.mpf("4.78e-6")
    rho_w_GeVcm3 = mp.mpf("1e-5") * rho_c0_GeVcm3
    rho_dm_GeVcm3 = mp.mpf("0.4")
    items.append({
        "paper": "arXiv:2112.10618v2 (EPJ Quantum Technol. 9, 12, 2022)",
        "location": "Sec. 4.3 (PDF p. 25)",
        "category": "checked_by_calculation",
        "kind": "order_of_magnitude_check",
        "computed": {
            "rho_w_GeV_cm3": float(f"{float(rho_w_GeVcm3):.3e}"),
            "rho_w_over_rho_DM": float(f"{float(rho_w_GeVcm3 / rho_dm_GeVcm3):.3e}"),
        },
        "residual_within_factor_10": bool(0.1 <= rho_w_GeVcm3 / mp.mpf("1e-10") <= 10.0),
        "finding": "10^-5 rho_c0 = 4.8e-11 GeV/cm^3 (~10^-10 GeV/cm^3) and rho_w/rho_DM = 1.2e-10 (~10^-10), matching printed order-of-magnitude statements.",
    })

    # Manual-reading note on v1->v2 and open problem statement
    items.append({
        "paper": "arXiv:2112.10618v1–v2 (EPJ Quantum Technol. 9, 12, 2022)",
        "location": "Sec. 4.3 (PDF pp. 25, 27)",
        "category": "manual_reading_only",
        "kind": "version_audit_and_open_statement",
        "finding": "Diff v1→v2 removes author comment macros and makes minor copy edits (no changes to Sec. 4.3 Eqs. (22)–(25)). Sec. 4.3 explicitly states 'The precise outcome for a domain wall incident on a strongly repulsive potential requires further detailed investigation' and assumes unperturbed passage pending simulations.",
    })
    return items


def main():
    audit = {
        "schema": "pc-1289-audit/1",
        "papers": {
            "stadnik_2020": audit_2006_00185v3(),
            "dms_2022": audit_2105_01894v2(),
            "qsnet_2022": audit_2112_10618v2(),
        },
    }
    Path("results_audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    n_calc = sum(1 for v in audit["papers"].values() for it in v if it["category"] == "checked_by_calculation")
    n_man = sum(1 for v in audit["papers"].values() for it in v if it["category"] == "manual_reading_only")
    print(f"WROTE results_audit.json: checked_by_calculation={n_calc}, manual_reading_only={n_man}")


if __name__ == "__main__":
    main()
