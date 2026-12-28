#!/usr/bin/env python3
"""Deterministic end-to-end verification suite for PC-1289.

Refuses `python3 -O`, verifies 80-dps Arb/SymPy theorem certificates, primary-source
audit residuals, compiles and executes live deterministic ISO C++17 PDE checks,
recomputes Richardson/GCI convergence from raw JSON rows, and emits SUMMARY_JSON.
"""
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: REFUSE_OPT_MODE: python3 -O is forbidden for verification")

import flint
import mpmath as mp
import sympy as sp

mp.mp.dps = 80
flint.ctx.dps = 80


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"ERROR: {msg}")


def richardson_gci(h_vals, f_vals):
    require(len(h_vals) >= 3 and len(f_vals) == len(h_vals), "RICHARDSON_BAD_LEN")
    require(all(x is not None for x in f_vals[-3:]), "RICHARDSON_MISSING_VAL")
    h3, h2, h1 = h_vals[-3], h_vals[-2], h_vals[-1]
    f3, f2, f1 = f_vals[-3], f_vals[-2], f_vals[-1]
    d21, d32 = f2 - f1, f3 - f2
    if abs(d21) < 1e-12 or d21 * d32 <= 0:
        return {"f_finest": f1, "order_p": None, "f_extrap": f1, "gci_abs": abs(d21), "gci_pct": 100.0 * abs(d21) / max(abs(f1), 1e-12)}
    r21, r32 = h2 / h1, h3 / h2
    s = 1.0 if (d32 / d21) > 0 else -1.0
    p = max(0.5, min(3.5, math.log(abs(d32 / d21)) / math.log(r21)))
    for _ in range(40):
        q = math.log((r21**p - s) / (r32**p - s))
        p_new = max(0.25, min(4.0, (1.0 / math.log(r21)) * (math.log(abs(d32 / d21)) + q)))
        if abs(p_new - p) < 1e-8:
            p = p_new
            break
        p = p_new
    f_ext = (r21**p * f1 - f2) / (r21**p - 1.0)
    gci_abs = 1.25 * abs(f1 - f2) / max(r21**p - 1.0, 0.25)
    return {
        "f_finest": f1,
        "order_p": p,
        "f_extrap": f_ext,
        "gci_abs": gci_abs,
        "gci_pct": 100.0 * gci_abs / max(abs(f_ext), 1e-12),
    }


def check_manifest_if_present(root: Path) -> int:
    mp_path = root / "manifest.json"
    if not mp_path.exists():
        return 0
    m = json.loads(mp_path.read_text(encoding="utf-8"))
    require(m.get("schema") == "pc-manifest/1", "MANIFEST_SCHEMA_BAD")
    require(m.get("problem") == "PC-001289", "MANIFEST_PROBLEM_BAD")
    files = m.get("files", {})
    require(len(files) >= 8, "MANIFEST_TOO_FEW_FILES")
    # Also forbid unrecorded extra files outside .git and manifest.json? Check recorded hashes first.
    for rel, info in files.items():
        p = root / rel
        require(p.is_file(), f"MANIFEST_MISSING_FILE: {rel}")
        data = p.read_bytes()
        require(len(data) == info["bytes"], f"MANIFEST_SIZE_MISMATCH: {rel}")
        sha = hashlib.sha256(data).hexdigest()
        require(sha == info["sha256"], f"MANIFEST_SHA256_MISMATCH: {rel}")
    return len(files)


def check_certs(root: Path) -> dict:
    p = root / "results_certs.json"
    require(p.is_file(), "MISSING_RESULTS_CERTS")
    c = json.loads(p.read_text(encoding="utf-8"))
    require(c.get("schema") == "pc-1289-certs/1", "CERTS_SCHEMA_BAD")
    require(c.get("dps") == 80, "CERTS_DPS_BAD")

    t1 = c["theorem1_screening"]
    require(t1["exact_1d_halfline_g_ge_2"] == "1/sqrt(g)", "THM1_HALFLINE_FORMULA_BAD")
    require(t1["exact_1d_halfline_0_le_g_le_2"] == "sqrt(1 - g/4)", "THM1_HALFLINE_LO_BAD")
    require(t1["sigma_0_exact"] == "4/3" and t1["sigma_half_exact"] == "2/3", "THM1_SIGMA_BAD")
    require(t1["c1_smooth_at_g2"] is True, "THM1_C1_BAD")

    # Live re-derivation of 1D half-line matching and sigma_0
    a, g = sp.symbols("a g", positive=True)
    require(sp.simplify(sp.solve(sp.Eq(a**4 + (g - 2) * a**2, (1 - a**2) ** 2), a)[0] - 1 / sp.sqrt(g)) == 0, "SYMPY_1D_FAIL")
    require(sp.integrate(1 - a**2, (a, -1, 1)) == sp.Rational(4, 3), "SYMPY_SIGMA0_FAIL")

    # Check Arb80 D_free(0.25) live
    d_free_025_live = 2 * (flint.arb(1) - flint.arb("0.25") ** 2).sqrt() / flint.arb("0.25")
    d_free_025_stored = flint.arb(t1["arb80_D_free_v025"])
    require(abs(float(d_free_025_live - d_free_025_stored)) < 1e-15, "THM1_DFREE_MISMATCH")

    # Check Stadnik Appendix A residuals
    require(t1["stadnik_A9_A10_residual"] == "0,0", "STADNIK_A9_A10_BAD")
    require(t1["stadnik_A19_A20_residual"] == "0,0", "STADNIK_A19_A20_BAD")
    for k in ("stadnik_A25_rel_err_50dps", "stadnik_A26_rel_err_50dps", "stadnik_A27_rel_err_50dps", "stadnik_A28_rel_err_50dps"):
        require(float(t1[k]) < 1e-40, f"STADNIK_A25_28_BAD: {k}")

    # Live SymPy check of linearized Stadnik joint-limit expansion & nonlinear path check
    e1, e2 = sp.symbols("e1 e2", positive=True)
    _aR_lin = e1 * (1 + 2 * e2) / (1 + 2 * e1 * e2)
    require(sp.simplify((_aR_lin - e1) - 2 * e1 * e2 * (1 - e1) / (1 + 2 * e1 * e2)) == 0, "THM1_LIN_JOINT_FAIL")
    require(sp.simplify(sp.series(_aR_lin.subs(e1, e2**2) - e2**2, e2, 0, 6).removeO() - (2 * e2**3 - 2 * e2**5)) == 0, "THM1_LIN_PATH_FAIL")
    jl = t1.get("joint_limit_nonlinear_check", [])
    require(len(jl) == 5 and all(jl[i]["a_R_over_e1"] > jl[i + 1]["a_R_over_e1"] > 1.0 for i in range(4)), "THM1_JOINT_LIMIT_BAD")
    require(jl[-1]["rem_over_e1_e2"] > 1.2 and jl[-1]["rem_over_e1_sq"] > 20.0, "THM1_JOINT_LIMIT_BAD")

    hs_rows = t1["hard_sphere_table"]
    hs_R2 = next((r for r in hs_rows if r["R"] == 2.0), None)
    # Float64 BVP residual floor ~ eps_mach / dr^2 ~ 1e-10; 40-dps forward ODE chk amplified by exp(2*2) ~ 55 -> ~2.8e-6
    require(hs_R2 is not None and hs_R2["max_residual"] < 1e-9 and hs_R2["mp_ode_chk_diff"] < 1e-5, "THM1_HS_R2_BAD")
    # Monotonicity: s_inf(R) decreases toward 1.0 as R increases
    s_vals = [r["s_inf"] for r in sorted(hs_rows, key=lambda x: x["R"])]
    require(all(s_vals[i] > s_vals[i + 1] > 1.0 for i in range(len(s_vals) - 1)), "THM1_SINF_NONMONOTONE")

    t2 = c["theorem2_wetting_pinchoff"]
    t_col_live = mp.gamma(mp.mpf(1) / 4) ** 2 / (4 * mp.sqrt(2 * mp.pi))
    try:
        t_col_stored = flint.arb(t2["bubble_collapse_time_over_R0_arb80"])
    except Exception:
        raise SystemExit("ERROR: THM2_TCOLLAPSE_MISMATCH")
    diff_col = abs(flint.arb(mp.nstr(t_col_live, 40)) - t_col_stored)
    require(bool(diff_col < flint.arb("1e-25")), "THM2_TCOLLAPSE_MISMATCH")
    require(float(t2["hard_sphere_contact_angle_deg"]) == 90.0, "THM2_CONTACT_BAD")
    require(t2["dms_exact_spinodal_g"] == "1/2", "THM2_DMS_SPINODAL_BAD")
    require(len(t2["catenoid_saddle_node_table"]) >= 8, "THM2_CATENOID_SHORT")
    # Check catenoid saddle-node z_crit increases monotonically with L/R and live-verify L/R = 6.0
    zc = [r["z_crit_over_R"] for r in t2["catenoid_saddle_node_table"]]
    require(all(zc[i] < zc[i + 1] for i in range(len(zc) - 1)), "THM2_CATENOID_NONMONOTONE")
    cat6 = next((r for r in t2["catenoid_saddle_node_table"] if r["L_over_R"] == 6.0), None)
    require(cat6 is not None, "THM2_CATENOID_LR6_MISSING")
    mp.mp.dps = 50
    def _zw6(al):
        cc = mp.sin(al) * mp.cos(al)
        return mp.cos(al) + cc * (mp.acosh(mp.mpf(6) / cc) - mp.acosh(1 / mp.cos(al)))
    _lo, _hi = mp.radians(28.0), mp.radians(30.0)
    _pg = (mp.sqrt(5) - 1) / 2
    for _ in range(60):
        _m1, _m2 = _hi - _pg * (_hi - _lo), _lo + _pg * (_hi - _lo)
        if _zw6(_m1) < _zw6(_m2):
            _lo = _m1
        else:
            _hi = _m2
    _z6_live = float(_zw6(0.5 * (_lo + _hi)))
    mp.mp.dps = 80
    require(abs(cat6["z_crit_over_R"] - _z6_live) < 1e-5, "THM2_CATENOID_LR6_BAD")

    dms_stat = t2.get("dms_static_solutions", [])
    dms_s24 = next((r for r in dms_stat if r["R"] == 2.0 and r["g"] == 4.0), None)
    dms_s15 = next((r for r in dms_stat if r["R"] == 1.5 and r["g"] == 0.5), None)
    require(
        dms_s24 is not None
        and dms_s24["max_residual"] < 1e-8
        and dms_s24["a_center"] < -0.9
        and dms_s24["r0_zero"] is not None
        and abs(dms_s24["E_ball_Rplus4"] - 94.9979) < 0.005
        and dms_s24.get("grid_diff_800_1600", 1.0) < 0.002,
        "THM2_DMS_STAT_24_BAD",
    )
    require(
        dms_s15 is not None
        and dms_s15["max_residual"] < 1e-8
        and dms_s15["a_center"] > 0.7
        and dms_s15["r0_zero"] is None
        and abs(dms_s15["E_ball_Rplus4"] - 13.1373) < 0.001,
        "THM2_DMS_STAT_15_BAD",
    )

    t3 = c["theorem3_prem_mapping"]
    require(abs(t3["prem_mean_rho_gcm3"] - 5.5136) < 0.02, "THM3_PREM_RHO_BAD")
    require(t3["prem_mass_rel_err_vs_5p9722e24"] < 0.005, "THM3_PREM_MASS_BAD")
    require(t3["prem_g_ratio_center"] > 2.3 and t3["prem_g_ratio_upper_crust"] < 0.55, "THM3_PREM_RATIO_BAD")

    return {
        "hs_s_inf_R2": hs_R2["s_inf"],
        "t_collapse_over_R0": round(float(t_col_live), 10),
        "catenoid_zcrit_LR6": cat6["z_crit_over_R"],
        "catenoid_zcrit_LR10": next(r["z_crit_over_R"] for r in t2["catenoid_saddle_node_table"] if r["L_over_R"] == 10.0),
        "dms_stat_R2_g4_E": dms_s24["E_ball_Rplus4"],
        "dms_stat_R2_g4_r0": dms_s24["r0_zero"],
        "prem_mean_rho": t3["prem_mean_rho_gcm3"],
        "prem_g_center_ratio": t3["prem_g_ratio_center"],
        "d_free_v025": round(float(d_free_025_live), 10),
    }


def check_audit(root: Path) -> dict:
    p = root / "results_audit.json"
    require(p.is_file(), "MISSING_RESULTS_AUDIT")
    a = json.loads(p.read_text(encoding="utf-8"))
    require(a.get("schema") == "pc-1289-audit/1", "AUDIT_SCHEMA_BAD")
    papers = a.get("papers", {})
    require(set(papers.keys()) == {"stadnik_2020", "dms_2022", "qsnet_2022"}, "AUDIT_PAPERS_BAD")

    n_calc = 0
    n_man = 0
    n_disc = 0
    for pname, items in papers.items():
        for it in items:
            cat = it.get("category")
            require(cat in ("checked_by_calculation", "manual_reading_only"), f"AUDIT_CAT_BAD: {pname}")
            if cat == "checked_by_calculation":
                require("computed" in it and isinstance(it["computed"], dict) and len(it["computed"]) > 0, "AUDIT_MISSING_COMPUTED")
                n_calc += 1
                if it.get("has_discrepancy") is True:
                    n_disc += 1
            else:
                n_man += 1
    require(n_calc >= 10 and n_man >= 3 and n_disc >= 4, "AUDIT_COUNTS_BAD")

    # Live SymPy check on the 4 flagged discrepancies
    v, phi, A_sym, phi0, lam, B_s, L_s = sp.symbols("v phi A_sym phi0 lam B_s L_s", positive=True)
    require(sp.series(1 / (1 - v**2), v, 0, 4).removeO().coeff(v, 2) / sp.series(1 / sp.sqrt(1 - v**2), v, 0, 4).removeO().coeff(v, 2) == 2, "AUDIT_DMS_EQ21_FAIL")
    require(sp.simplify((2 * L_s) ** 2 * (L_s * sp.sqrt(2 * B_s)) / (sp.Rational(4, 3) * sp.sqrt(2 * B_s) * L_s**3)) == 3, "AUDIT_DMS_EQ20_FAIL")
    require(sp.simplify(sp.sqrt(2 * lam) * phi0 * sp.sqrt(2 / (lam * phi0**2))) == 2, "AUDIT_QSNET_MEFF_FAIL")
    require(sp.simplify(sp.discriminant(2 * phi**2 - 2 * phi + A_sym, phi).subs(A_sym, sp.Rational(1, 2))) == 0, "AUDIT_DMS_SPINODAL_FAIL")

    return {"audit_calc": n_calc, "audit_manual": n_man, "audit_discrepancies": n_disc}


def check_pde(root: Path) -> dict:
    p = root / "results_pde.json"
    require(p.is_file(), "MISSING_RESULTS_PDE")
    d = json.loads(p.read_text(encoding="utf-8"))
    require(d.get("schema") == "pc-1289-pde/1", "PDE_SCHEMA_BAD")
    suites = d["suites"]
    for sname in ("A_convergence", "B_controls", "C_scans", "D_prem_geom_dms", "E_remnants"):
        require(sname in suites, f"PDE_MISSING_SUITE: {sname}")

    # Suite A: recompute Richardson extrapolation from raw runs for ALL 6 rows
    sa = suites["A_convergence"]
    expected_rows = ("R2_g0.4_v0.25", "R2_g4_v0.25", "R2_g12_v0.25", "R2_g4_v0.55", "R1_g4_v0.25", "R4_g4_v0.25")
    conv_summary = {}
    for name in expected_rows:
        require(name in sa, f"PDE_MISSING_CONV_ROW: {name}")
        runs = sa[name]["runs"]
        require(len(runs) >= 6, f"PDE_CONV_TOO_FEW_GRIDS: {name}")
        hs = [r["h"] for r in runs]
        require(all(hs[i] > hs[i + 1] for i in range(len(hs) - 1)), f"PDE_CONV_H_ORDER: {name}")
        for r in runs:
            require(r["strictly_causal"] is True, f"PDE_NOT_CAUSAL: {r['label']}")
            require(r["probes"]["upstream"]["cross_count"] == 1, f"PDE_UP_CROSS_CNT: {r['label']}")
            require(r["probes"]["downstream"]["cross_count"] == 1, f"PDE_DN_CROSS_CNT: {r['label']}")
            require(r["probes"]["equator"]["cross_count"] == 1, f"PDE_EQ_CROSS_CNT: {r['label']}")
            require(r["probes"]["downstream"]["first_cross"] < r["t_end"] - 1.0, f"PDE_DN_AFTER_TEND: {r['label']}")
            require(r["static_1d_residual"] < 1e-9 and r["static_2d_residual"] < 1e-9, f"PDE_STATIC_RES_BAD: {r['label']}")
        dn_vals = [r["probes"]["downstream"]["first_cross"] for r in runs]
        dose_vals = [r["probes"]["downstream"]["dose"] for r in runs]
        ri_dn = richardson_gci(hs, dn_vals)
        ri_dose = richardson_gci(hs, dose_vals)
        require(ri_dn["gci_pct"] < 1.5, f"PDE_GCI_TOO_LARGE: {name} {ri_dn['gci_pct']}")
        # Verify stored Richardson agrees with live recomputation
        stored_ext = sa[name]["richardson_downstream"]["f_extrap"]
        require(abs(ri_dn["f_extrap"] - stored_ext) < 1e-4, f"PDE_RICH_MISMATCH: {name}")
        conv_summary[name] = {
            "dn_finest": round(ri_dn["f_finest"], 4),
            "dn_extrap": round(ri_dn["f_extrap"], 4),
            "dn_gci_pct": round(ri_dn["gci_pct"], 3),
            "dose_finest": round(ri_dose["f_finest"], 4),
            "up_finest": round(runs[-1]["probes"]["upstream"]["first_cross"], 4),
            "eq_finest": round(runs[-1]["probes"]["equator"]["first_cross"], 4),
        }

    # Check exact physical ordering in g scan:
    # downstream crossing strictly increases with g; clock dose shows weak-coupling
    # broadening peak above D_free(0.25) near g=0.4, then strictly decreases for g >= 0.4.
    cg = suites["C_scans"]["coupling_g"]
    require(len(cg) >= 9, "PDE_GSCAN_SHORT")
    dn_g = [r["probes"]["downstream"]["first_cross"] for r in cg]
    dose_g = [r["probes"]["downstream"]["dose"] for r in cg]
    d_free_025 = 2.0 * math.sqrt(1.0 - 0.25**2) / 0.25
    require(all(dn_g[i] < dn_g[i + 1] for i in range(len(dn_g) - 1)), "PDE_GSCAN_DN_NONMONOTONE")
    require(dose_g[1] > dose_g[0] > d_free_025, "PDE_GSCAN_WEAK_PEAK_BAD")
    require(all(dose_g[i] > dose_g[i + 1] for i in range(1, len(dose_g) - 1)), "PDE_GSCAN_DOSE_NONMONOTONE")

    # Controls verification
    sb = suites["B_controls"]
    require(sb["free_g0_exact"]["free_test_max_u"] == 0.0, "CTRL_FREE_U_NONZERO")
    require(abs(sb["free_g0_exact"]["probes"]["downstream"]["first_cross"] - 8.0) < 1e-3, "CTRL_FREE_DN_BAD")
    e_drift_rel = sb["energy_no_sponge"]["E_tot_max_drift"] / max(abs(sb["energy_no_sponge"]["E_tot_start"]), 1.0)
    # O(h^2) perturbation-form cross-term / discrete-gradient residual: 1.68% (h=0.25) -> 0.57% (h=0.15) -> 0.28% (pad=58)
    require(e_drift_rel < 1e-2, f"CTRL_ENERGY_DRIFT_BAD: {e_drift_rel}")
    # Check Yoshida4 vs Verlet at h=0.125
    r_v2 = next(r for r in sa["R2_g4_v0.25"]["runs"] if abs(r["h"] - 0.125) < 1e-6)
    require(abs(sb["yoshida4_h0125"]["probes"]["downstream"]["first_cross"] - r_v2["probes"]["downstream"]["first_cross"]) < 0.05, "CTRL_YOSHIDA4_MISMATCH")
    require(abs(sb["subcell16_h0125"]["probes"]["downstream"]["first_cross"] - r_v2["probes"]["downstream"]["first_cross"]) < 0.2, "CTRL_SUBCELL16_MISMATCH")
    require(abs(sb["box_plus12_R2"]["probes"]["downstream"]["first_cross"] - r_v2["probes"]["downstream"]["first_cross"]) < 0.02, "CTRL_BOX_R2_MISMATCH")
    require(abs(sb["zgap10_R2"]["probes"]["downstream"]["first_cross"] - r_v2["probes"]["downstream"]["first_cross"]) < 0.02, "CTRL_ZGAP_R2_MISMATCH")
    r_v4 = next(r for r in sa["R4_g4_v0.25"]["runs"] if abs(r["h"] - 0.125) < 1e-6)
    require(abs(sb["box_plus12_R4"]["probes"]["downstream"]["first_cross"] - r_v4["probes"]["downstream"]["first_cross"]) < 0.02, "CTRL_BOX_R4_MISMATCH")

    # PREM vs uniform comparison
    prem_r2_g4 = next(r for r in suites["D_prem_geom_dms"]["prem"] if r["label"] == "prem_R2_g4.0")
    unif_r2_g4 = next(r for r in sa["R2_g4_v0.25"]["runs"] if abs(r["h"] - 0.10) < 1e-6)
    require(prem_r2_g4["static_1d_center"] < unif_r2_g4["static_1d_center"], "PREM_CENTER_NOT_LOWER")

    # Remnants ringdown decay
    rems = suites["E_remnants"]
    for r in rems:
        require(r["strictly_causal"] is True, f"REM_NOT_CAUSAL: {r['label']}")
        require(r["E_excess_ball_end"] < 0.05 * r["E_excess_ball_peak"], f"REM_NOT_DECAYED: {r['label']}")

    # Live deterministic compile + replay of C++17 solver
    cpp_src = root / "solver_pc1289.cpp"
    require(cpp_src.is_file(), "MISSING_SOLVER_CPP")
    with tempfile.TemporaryDirectory() as td:
        exe = str(Path(td) / "solver_seq")
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-Wno-unknown-pragmas", "-ffp-contract=off", str(cpp_src), "-o", exe],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        # Live test 1: g=0 exact free wall
        r_free = json.loads(subprocess.run(
            [exe, "--R", "2", "--g", "0", "--v", "0.25", "--h", "0.25", "--pad_r", "16", "--pad_z", "16", "--t_end", "20", "--free_test"],
            check=True, stdout=subprocess.PIPE, text=True,
        ).stdout)
        require(r_free["free_test_max_u"] == 0.0, "LIVE_FREE_U_NONZERO")
        require(abs(r_free["probes"]["upstream"]["first_cross"] + 8.0) < 1e-4, "LIVE_FREE_UP_BAD")

        # Live test 2: exact match to stored conv_R2_g4_v0.25_h0.25
        r_ref = next(r for r in sa["R2_g4_v0.25"]["runs"] if abs(r["h"] - 0.25) < 1e-6)
        r_live = json.loads(subprocess.run(
            [exe, "--R", "2", "--g", "4", "--v", "0.25", "--h", "0.25", "--pad_r", "46", "--pad_z", "46", "--t_end", "48", "--subcell", "8"],
            check=True, stdout=subprocess.PIPE, text=True,
        ).stdout)
        live_dn_diff = abs(r_live["probes"]["downstream"]["first_cross"] - r_ref["probes"]["downstream"]["first_cross"])
        require(live_dn_diff < 1e-6, f"LIVE_PDE_MISMATCH: {live_dn_diff}")

    return {
        "conv": conv_summary,
        "energy_no_sponge_rel_drift": float(f"{e_drift_rel:.4e}"),
        "live_pde_dn_diff": float(f"{live_dn_diff:.3e}"),
        "prem_R2_g4_dn": round(prem_r2_g4["probes"]["downstream"]["first_cross"], 4),
        "prem_R2_g4_a_center": round(prem_r2_g4["static_1d_center"], 6),
        "unif_R2_g4_a_center": round(unif_r2_g4["static_1d_center"], 6),
        "prem_R2_g4_dose": round(prem_r2_g4["probes"]["downstream"]["dose"], 4),
    }


def check_rev1(root: Path) -> dict:
    p = root / "results_rev1.json"
    require(p.is_file(), "MISSING_RESULTS_REV1")
    r1 = json.loads(p.read_text(encoding="utf-8"))
    require(r1.get("schema") == "pc-1289-rev1/1", "REV1_SCHEMA_BAD")

    pde = json.loads((root / "results_pde.json").read_text(encoding="utf-8"))
    prem_list = pde["suites"]["D_prem_geom_dms"]["prem"]
    unif_list = r1["unif_eq_prem_R2_t52"]
    require(len(unif_list) == 4, "REV1_UNIF_LEN_BAD")

    # Equal-window PREM vs uniform verification + delay denominator (t_dn_unif - R/v)
    prem_metrics = {}
    for u in unif_list:
        g = u["g"]
        pr = next((x for x in prem_list if x["R"] == 2.0 and x["g"] == g), None)
        require(pr is not None, f"REV1_PREM_MISSING_G{g}")
        require(u["strictly_causal"] is True and pr["strictly_causal"] is True, "REV1_PREM_NOT_CAUSAL")
        require(u["t_start"] == pr["t_start"] and u["t_end"] == pr["t_end"], "REV1_WINDOW_MISMATCH")
        require(u["Lr"] == pr["Lr"] and u["Lz"] == pr["Lz"] and u["h"] == pr["h"], "REV1_GRID_MISMATCH")
        Rv = u["R"] / u["v"]
        du, dp = u["probes"]["downstream"]["first_cross"], pr["probes"]["downstream"]["first_cross"]
        delay_pct = 100.0 * (dp - du) / (du - Rv)
        dose_u, dose_p = u["probes"]["downstream"]["dose"], pr["probes"]["downstream"]["dose"]
        dose_pct = 100.0 * (dose_p - dose_u) / dose_u
        prem_metrics[g] = {"delay_pct": round(delay_pct, 2), "dose_pct": round(dose_pct, 2)}
    # Explicitly verify PREM lowers downstream dose at both g=0.4 and g=2.0, and boosts at g=4 and g=12
    require(prem_metrics[0.4]["dose_pct"] < 0 and prem_metrics[2.0]["dose_pct"] < 0, "REV1_PREM_G2_SIGN_BAD")
    require(prem_metrics[4.0]["dose_pct"] > 0 and prem_metrics[12.0]["dose_pct"] > 0, "REV1_PREM_G4_SIGN_BAD")

    # Equal-window coupling scan verification (t=[-32, 56], pad=50)
    g56 = r1["coupling_g_eq56"]
    require(len(g56) == 9, "REV1_GSCAN_LEN_BAD")
    w0 = (g56[0]["t_start"], g56[0]["t_end"], g56[0]["Lr"], g56[0]["Lz"])
    for r in g56:
        require(r["strictly_causal"] is True, "REV1_GSCAN_NOT_CAUSAL")
        require((r["t_start"], r["t_end"], r["Lr"], r["Lz"]) == w0, "REV1_GSCAN_WINDOW_MISMATCH")
    doses56 = [r["probes"]["downstream"]["dose"] for r in g56]
    max_idx = max(range(len(doses56)), key=lambda i: doses56[i])
    require(g56[max_idx]["g"] == 0.4, "REV1_GSCAN_MAX_NOT_G04")

    # Sign-aware closed negative-core verification through t=120
    dms_runs = r1["dms_sign_contours"]
    d120 = next((x for x in dms_runs if x["label"] == "dms_R2_g4_v025_t120"), None)
    d120h = next((x for x in dms_runs if x["label"] == "dms_R2_g4_v025_t120_h010"), None)
    d15 = next((x for x in dms_runs if x["label"] == "dms_R15_g05_v015_sign"), None)
    require(d120 is not None and d120h is not None and d15 is not None, "REV1_DMS_MISSING")
    for r in (d120, d120h, d15):
        require(r["strictly_causal"] is True, f"REV1_DMS_NOT_CAUSAL: {r['label']}")
    sn_120 = [s for s in d120["sign_contours"] if s["t"] >= 56.0]
    require(len(sn_120) >= 17, "REV1_DMS_TOO_FEW_SNAPS")
    for s in sn_120:
        require(s["core_09R_max_a"] < -0.05, "REV1_DMS_CORE_NOT_NEG")
        require(s["max_shell_min_a"] > 0.95, "REV1_DMS_EXT_NOT_POS")
        require(s["all_rays_single_cross"] is True, "REV1_DMS_CONTOUR_NOT_CLOSED")
    sn_120h = [s for s in d120h["sign_contours"] if s["t"] >= 60.0]
    require(len(sn_120h) >= 9, "REV1_DMS_H010_TOO_FEW_SNAPS")
    for s in sn_120h:
        require(s["core_09R_max_a"] < -0.05 and s["max_shell_min_a"] > 0.95 and s["all_rays_single_cross"] is True, "REV1_DMS_H010_BAD")
    # Spinodal control g=0.5 should end with 0 crossings and positive core
    last15 = d15["sign_contours"][-1]
    require(last15["core_a_center"] > 0.7 and all(c == 0 for c in last15["ray_cross_cnt"]), "REV1_DMS_SPINODAL_BAD")

    return {
        "dms_t120_E_end": round(d120["E_excess_ball_end"], 4),
        "dms_t120_closed_snaps": f"{len(sn_120)}/{len(sn_120)}",
        "dms_t120_end_smin": round(sn_120[-1]["max_shell_min_a"], 4),
        "prem_R2_g2_dose_pct": prem_metrics[2.0]["dose_pct"],
        "prem_R2_g4_delay_pct": prem_metrics[4.0]["delay_pct"],
        "prem_R2_g4_dose_pct": prem_metrics[4.0]["dose_pct"],
    }


def main():
    root = Path(__file__).resolve().parent
    n_manifest = check_manifest_if_present(root)
    c_sum = check_certs(root)
    a_sum = check_audit(root)
    p_sum = check_pde(root)
    r_sum = check_rev1(root)

    summary = {
        "claim_type": "partial_result",
        "problem": "PC-001289",
        "manifest_files_ok": n_manifest,
        "thm1_d_free_v025": c_sum["d_free_v025"],
        "thm1_hs_s_inf_R2": c_sum["hs_s_inf_R2"],
        "thm2_catenoid_zcrit_LR6": c_sum["catenoid_zcrit_LR6"],
        "thm2_catenoid_zcrit_LR10": c_sum["catenoid_zcrit_LR10"],
        "thm2_dms_stat_R2_g4_E": c_sum["dms_stat_R2_g4_E"],
        "thm2_dms_stat_R2_g4_r0": c_sum["dms_stat_R2_g4_r0"],
        "thm2_t_collapse_over_R0": c_sum["t_collapse_over_R0"],
        "thm3_prem_g_center_ratio": c_sum["prem_g_center_ratio"],
        "thm3_prem_mean_rho_gcm3": c_sum["prem_mean_rho"],
        "audit_calc_items": a_sum["audit_calc"],
        "audit_discrepancies": a_sum["audit_discrepancies"],
        "audit_manual_items": a_sum["audit_manual"],
        "conv_R1_g4_v025_dn": p_sum["conv"]["R1_g4_v0.25"]["dn_finest"],
        "conv_R1_g4_v025_ext": p_sum["conv"]["R1_g4_v0.25"]["dn_extrap"],
        "conv_R2_g04_v025_dn": p_sum["conv"]["R2_g0.4_v0.25"]["dn_finest"],
        "conv_R2_g04_v025_ext": p_sum["conv"]["R2_g0.4_v0.25"]["dn_extrap"],
        "conv_R2_g12_v025_dn": p_sum["conv"]["R2_g12_v0.25"]["dn_finest"],
        "conv_R2_g12_v025_ext": p_sum["conv"]["R2_g12_v0.25"]["dn_extrap"],
        "conv_R2_g4_v025_dn": p_sum["conv"]["R2_g4_v0.25"]["dn_finest"],
        "conv_R2_g4_v025_ext": p_sum["conv"]["R2_g4_v0.25"]["dn_extrap"],
        "conv_R2_g4_v055_dn": p_sum["conv"]["R2_g4_v0.55"]["dn_finest"],
        "conv_R2_g4_v055_ext": p_sum["conv"]["R2_g4_v0.55"]["dn_extrap"],
        "conv_R4_g4_v025_dn": p_sum["conv"]["R4_g4_v0.25"]["dn_finest"],
        "conv_R4_g4_v025_ext": p_sum["conv"]["R4_g4_v0.25"]["dn_extrap"],
        "dms_t120_E_end": r_sum["dms_t120_E_end"],
        "dms_t120_closed_snaps": r_sum["dms_t120_closed_snaps"],
        "dms_t120_end_smin": r_sum["dms_t120_end_smin"],
        "energy_no_sponge_rel_drift": p_sum["energy_no_sponge_rel_drift"],
        "live_pde_dn_diff": p_sum["live_pde_dn_diff"],
        "prem_R2_g2_dose_pct": r_sum["prem_R2_g2_dose_pct"],
        "prem_R2_g4_a_center": p_sum["prem_R2_g4_a_center"],
        "prem_R2_g4_delay_pct": r_sum["prem_R2_g4_delay_pct"],
        "prem_R2_g4_dn": p_sum["prem_R2_g4_dn"],
        "prem_R2_g4_dose": p_sum["prem_R2_g4_dose"],
        "prem_R2_g4_dose_pct": r_sum["prem_R2_g4_dose_pct"],
    }
    print("VERIFY_OK PC-001289")
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
