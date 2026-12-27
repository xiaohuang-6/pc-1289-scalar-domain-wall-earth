#!/usr/bin/env python3
"""Run the full PC-1289 C++17 PDE campaign (intended for Slurm CPU compute node)."""
import json
import math
import subprocess
import sys
import time
from pathlib import Path

assert __debug__ and sys.flags.optimize == 0, "Refusing python -O optimized mode"


def run_case(exe: str, args: list, label: str) -> dict:
    t0 = time.time()
    cmd = [exe] + args + ["--label", label]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    data = json.loads(res.stdout)
    data["wall_sec"] = round(time.time() - t0, 3)
    print(
        f"[{label}] R={data['R']} g={data['g']} v={data['v']} h={data['h']} "
        f"prof={data['profile']} model={data['model']} rw={data['wall_rw']} "
        f"causal={data['strictly_causal']} "
        f"up={data['probes']['upstream']['first_cross']} "
        f"eq={data['probes']['equator']['first_cross']} "
        f"dn={data['probes']['downstream']['first_cross']} "
        f"dose={data['probes']['downstream']['dose']} "
        f"ang={data['mean_contact_angle_deg']} pinch={data['pinch_off_detected']} "
        f"({data['wall_sec']:.2f}s)",
        flush=True,
    )
    return data


def richardson_gci(h_vals, f_vals):
    """Given 3+ finest grids (descending h), compute observed order p, Richardson f_inf, and GCI%."""
    if any(x is None for x in f_vals[-3:]):
        return None
    h3, h2, h1 = h_vals[-3], h_vals[-2], h_vals[-1]
    f3, f2, f1 = f_vals[-3], f_vals[-2], f_vals[-1]
    d21 = f2 - f1
    d32 = f3 - f2
    if abs(d21) < 1e-12 or d21 * d32 <= 0:
        return {"f1": f1, "f2": f2, "f3": f3, "order_p": None, "f_extrap": f1, "err_est": abs(d21)}
    r21 = h2 / h1
    r32 = h3 / h2
    # Fixed-point solve for non-uniform ratio p (Celik et al. 2008 JFE)
    s = 1.0 if (d32 / d21) > 0 else -1.0
    p = max(0.5, min(3.5, math.log(abs(d32 / d21)) / math.log(r21)))
    for _ in range(40):
        q = math.log((r21**p - s) / (r32**p - s))
        p_new = (1.0 / math.log(r21)) * (math.log(abs(d32 / d21)) + q)
        p_new = max(0.25, min(4.0, p_new))
        if abs(p_new - p) < 1e-8:
            p = p_new
            break
        p = p_new
    f_ext = (r21**p * f1 - f2) / (r21**p - 1.0)
    # Roache GCI (Fs = 1.25 for 3+ grids)
    gci_abs = 1.25 * abs(f1 - f2) / max(r21**p - 1.0, 0.25)
    return {
        "h_finest": h1,
        "f_finest": round(f1, 6),
        "order_p": round(p, 4),
        "f_extrap": round(f_ext, 6),
        "gci_abs": round(gci_abs, 6),
        "gci_pct": round(100.0 * gci_abs / max(abs(f_ext), 1e-12), 4),
    }


def main():
    exe = sys.argv[1]
    out_path = Path(sys.argv[2])
    threads = int(sys.argv[3]) if len(sys.argv) > 3 else 16
    th_arg = ["--threads", str(threads)]

    results = {"schema": "pc-1289-pde/1", "threads": threads, "suites": {}}

    # SUITE A: Full Convergence Table for ALL 6 #10029 rows + extended R=4 window!
    conv_specs = [
        # (name, R, g, v, t_end, pad, h_list)
        ("R2_g0.4_v0.25", 2.0, 0.4, 0.25, 44.0, 44.0, [0.25, 0.20, 0.1666667, 0.125, 0.10, 0.0666667]),
        ("R2_g4_v0.25",   2.0, 4.0, 0.25, 48.0, 46.0, [0.25, 0.20, 0.1666667, 0.125, 0.10, 0.0666667, 0.05]),
        ("R2_g12_v0.25",  2.0, 12.0, 0.25, 52.0, 48.0, [0.25, 0.20, 0.1666667, 0.125, 0.10, 0.0666667]),
        ("R2_g4_v0.55",   2.0, 4.0, 0.55, 28.0, 28.0, [0.25, 0.20, 0.1666667, 0.125, 0.10, 0.0666667]),
        ("R1_g4_v0.25",   1.0, 4.0, 0.25, 36.0, 36.0, [0.25, 0.20, 0.1666667, 0.125, 0.10, 0.0666667]),
        ("R4_g4_v0.25",   4.0, 4.0, 0.25, 76.0, 56.0, [0.25, 0.20, 0.1666667, 0.125, 0.10, 0.0666667]),
    ]
    suite_a = {}
    for name, R, g, v, t_end, pad, hs in conv_specs:
        rows = []
        for h in hs:
            args = [
                "--R", str(R), "--g", str(g), "--v", str(v), "--h", str(h),
                "--pad_r", str(pad), "--pad_z", str(pad), "--t_end", str(t_end),
                "--subcell", "8",
            ] + th_arg
            # Dump waveform/geom on the second-finest (h=0.10) or finest R=2/R=4
            if h == 0.10 and name in ("R2_g0.4_v0.25", "R2_g4_v0.25", "R2_g12_v0.25", "R4_g4_v0.25"):
                args += ["--dump_ts", "--dump_contour", "--dump_static"]
            rows.append(run_case(exe, args, f"conv_{name}_h{h}"))
        dn_vals = [r["probes"]["downstream"]["first_cross"] for r in rows]
        up_vals = [r["probes"]["upstream"]["first_cross"] for r in rows]
        eq_vals = [r["probes"]["equator"]["first_cross"] for r in rows]
        dose_vals = [r["probes"]["downstream"]["dose"] for r in rows]
        suite_a[name] = {
            "runs": rows,
            "richardson_downstream": richardson_gci(hs, dn_vals),
            "richardson_upstream": richardson_gci(hs, up_vals),
            "richardson_equator": richardson_gci(hs, eq_vals),
            "richardson_downstream_dose": richardson_gci(hs, dose_vals),
        }
    results["suites"]["A_convergence"] = suite_a

    # SUITE B: Independent Verification Controls
    suite_b = {}
    suite_b["free_g0_exact"] = run_case(
        exe, ["--R", "2", "--g", "0", "--v", "0.25", "--h", "0.15", "--pad_r", "24", "--pad_z", "24", "--t_end", "44", "--free_test"] + th_arg,
        "ctrl_free_g0",
    )
    suite_b["energy_no_sponge"] = run_case(
        exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.15", "--pad_r", "42", "--pad_z", "42", "--t_end", "36", "--no_sponge"] + th_arg,
        "ctrl_energy_no_sponge",
    )
    suite_b["yoshida4_h0125"] = run_case(
        exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "46", "--pad_z", "46", "--t_end", "48", "--stepper", "yoshida4"] + th_arg,
        "ctrl_yoshida4",
    )
    suite_b["subcell16_h0125"] = run_case(
        exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "46", "--pad_z", "46", "--t_end", "48", "--subcell", "16"] + th_arg,
        "ctrl_subcell16",
    )
    suite_b["smooth_eps01_h010"] = run_case(
        exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.10", "--pad_r", "46", "--pad_z", "46", "--t_end", "48", "--profile", "smooth", "--smooth_eps", "0.1"] + th_arg,
        "ctrl_smooth_eps01",
    )
    suite_b["box_plus12_R2"] = run_case(
        exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "58", "--pad_z", "58", "--t_end", "48"] + th_arg,
        "ctrl_box_plus12_R2",
    )
    suite_b["zgap10_R2"] = run_case(
        exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "54", "--pad_z", "54", "--z_gap", "10", "--t_end", "48"] + th_arg,
        "ctrl_zgap10_R2",
    )
    suite_b["box_plus12_R4"] = run_case(
        exe, ["--R", "4", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "68", "--pad_z", "68", "--t_end", "76"] + th_arg,
        "ctrl_box_plus12_R4",
    )
    results["suites"]["B_controls"] = suite_b

    # SUITE C: Multi-Axis Parameter Scan (coupling g, speed v, radius R)
    suite_c_g = []
    for gv in [0.1, 0.4, 1.0, 2.0, 4.0, 8.0, 12.0, 30.0, 100.0]:
        t_end = 56.0 if gv >= 30.0 else 48.0
        pad = 50.0 if gv >= 30.0 else 46.0
        suite_c_g.append(run_case(
            exe, ["--R", "2", "--g", str(gv), "--v", "0.25", "--h", "0.10", "--pad_r", str(pad), "--pad_z", str(pad), "--t_end", str(t_end)] + th_arg,
            f"scan_g_{gv}",
        ))
    suite_c_v = []
    for vv in [0.08, 0.15, 0.25, 0.40, 0.55, 0.75, 0.90]:
        if vv <= 0.10:
            t_end, pad, h_use = 120.0, 80.0, 0.15
        elif vv <= 0.16:
            t_end, pad, h_use = 75.0, 58.0, 0.125
        else:
            t_end, pad, h_use = max(24.0, 20.0 / vv + 24.0), max(30.0, 14.0 / vv + 16.0), 0.10
        extra = ["--dump_contour"] if vv in (0.15, 0.25) else []
        suite_c_v.append(run_case(
            exe, ["--R", "2", "--g", "4", "--v", str(vv), "--h", str(h_use), "--pad_r", str(pad), "--pad_z", str(pad), "--t_end", str(t_end)] + extra + th_arg,
            f"scan_v_{vv}",
        ))
    suite_c_R = []
    for Rv in [0.5, 1.0, 2.0, 4.0, 6.0]:
        if Rv <= 2.0:
            t_end, pad, h_use = 48.0, 46.0, 0.10
        elif Rv == 4.0:
            t_end, pad, h_use = 76.0, 56.0, 0.10
        else:
            t_end, pad, h_use = 115.0, 78.0, 0.15
        suite_c_R.append(run_case(
            exe, ["--R", str(Rv), "--g", "4", "--v", "0.25", "--h", str(h_use), "--pad_r", str(pad), "--pad_z", str(pad), "--t_end", str(t_end)] + th_arg,
            f"scan_R_{Rv}",
        ))
    # Slow hard-sphere wetting / pinch-off checks
    suite_c_pinch = []
    for vv in [0.15, 0.25]:
        t_end, pad = (90.0, 66.0) if vv == 0.15 else (62.0, 52.0)
        suite_c_pinch.append(run_case(
            exe, ["--R", "2", "--g", "30", "--v", str(vv), "--h", "0.10", "--pad_r", str(pad), "--pad_z", str(pad), "--t_end", str(t_end), "--dump_contour", "--dump_ts"] + th_arg,
            f"pinch_g30_v{vv}",
        ))
    results["suites"]["C_scans"] = {
        "coupling_g": suite_c_g,
        "speed_v": suite_c_v,
        "radius_R": suite_c_R,
        "hard_sphere_pinch": suite_c_pinch,
    }

    # SUITE D: PREM Earth vs Uniform, Curved Wall Geometry, and Asymmetric DMS Contrast
    suite_d_prem = []
    for gv in [0.4, 2.0, 4.0, 12.0]:
        args = ["--R", "2", "--g", str(gv), "--v", "0.25", "--h", "0.10", "--pad_r", "48", "--pad_z", "48", "--t_end", "52", "--profile", "prem"]
        if gv == 4.0:
            args += ["--dump_ts", "--dump_static"]
        suite_d_prem.append(run_case(exe, args + th_arg, f"prem_R2_g{gv}"))
    suite_d_prem.append(run_case(
        exe, ["--R", "4", "--g", "4", "--v", "0.25", "--h", "0.10", "--pad_r", "56", "--pad_z", "56", "--t_end", "76", "--profile", "prem"] + th_arg,
        "prem_R4_g4",
    ))

    suite_d_curved = [
        run_case(
            exe, ["--R", "2", "--g", "0", "--v", "0.25", "--h", "0.125", "--pad_r", "42", "--pad_z", "42", "--z_gap", "4", "--t_end", "16", "--wall_rw", "-40", "--free_test"] + th_arg,
            "curved_concave_rw40_free",
        ),
        run_case(
            exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "42", "--pad_z", "42", "--z_gap", "4", "--t_end", "16", "--wall_rw", "-40"] + th_arg,
            "curved_concave_rw40_g4",
        ),
        run_case(
            exe, ["--R", "2", "--g", "0", "--v", "0.92", "--h", "0.125", "--pad_r", "42", "--pad_z", "42", "--z_gap", "4", "--t_end", "18", "--wall_rw", "45", "--free_test"] + th_arg,
            "curved_convex_rw45_free",
        ),
        run_case(
            exe, ["--R", "2", "--g", "4", "--v", "0.92", "--h", "0.125", "--pad_r", "42", "--pad_z", "42", "--z_gap", "4", "--t_end", "18", "--wall_rw", "45"] + th_arg,
            "curved_convex_rw45_g4",
        ),
    ]
    suite_d_dms = [
        run_case(
            exe, ["--model", "dms", "--R", "1.5", "--g", "0.5", "--v", "0.15", "--h", "0.125", "--pad_r", "48", "--pad_z", "48", "--t_end", "70", "--dump_contour"] + th_arg,
            "dms_R15_g05_v015",
        ),
        run_case(
            exe, ["--model", "dms", "--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "46", "--pad_z", "46", "--t_end", "65", "--dump_contour"] + th_arg,
            "dms_R2_g4_v025",
        ),
    ]
    results["suites"]["D_prem_geom_dms"] = {
        "prem": suite_d_prem,
        "curved_wall": suite_d_curved,
        "dms_contrast": suite_d_dms,
    }

    # SUITE E: Long-time Remnant / Ringdown Check (well past downstream crossing)
    suite_e = [
        run_case(exe, ["--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "56", "--pad_z", "56", "--t_end", "72"] + th_arg, "remnant_R2_g4"),
        run_case(exe, ["--R", "2", "--g", "12", "--v", "0.25", "--h", "0.125", "--pad_r", "58", "--pad_z", "58", "--t_end", "76"] + th_arg, "remnant_R2_g12"),
        run_case(exe, ["--R", "2", "--g", "100", "--v", "0.25", "--h", "0.125", "--pad_r", "60", "--pad_z", "60", "--t_end", "80"] + th_arg, "remnant_R2_g100"),
        run_case(exe, ["--R", "4", "--g", "4", "--v", "0.25", "--h", "0.125", "--pad_r", "68", "--pad_z", "68", "--t_end", "96"] + th_arg, "remnant_R4_g4"),
    ]
    results["suites"]["E_remnants"] = suite_e

    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"ALL_SUITES_DONE wrote {out_path} ({out_path.stat().st_size} bytes)", flush=True)


if __name__ == "__main__":
    main()
