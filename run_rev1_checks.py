#!/usr/bin/env python3
"""Run Rev-1 targeted Slurm CPU PDE checks for PC-1289:
1. Equal-window uniform vs PREM Earth comparison (R=2, g=0.4, 2, 4, 12; t=[-32, 52], pad=48, h=0.10).
2. Equal-window coupling scan (R=2, g=0.1..100; t=[-32, 56], pad=50, h=0.10).
3. Extended-interval asymmetric DMS with sign-aware closed-core contours:
   - dms_R2_g4_v025_t120 (h=0.125, pad=72, t_end=120, strictly causal)
   - dms_R2_g4_v025_t120_h010 (h=0.10, pad=72, t_end=120, strictly causal grid check)
   - dms_R15_g05_v015_sign (h=0.125, pad=48, t_end=70, strictly causal spinodal control)
"""
import json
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
    sc_note = ""
    if "sign_contours" in data and data["sign_contours"]:
        last = data["sign_contours"][-1]
        n_closed = sum(1 for s in data["sign_contours"] if s["closed_neg_core"])
        sc_note = (
            f" sc={n_closed}/{len(data['sign_contours'])}"
            f" end_cmax={last['core_max_a']} end_smin={last['max_shell_min_a']}"
            f" end_r0=[{last['r0_min']},{last['r0_max']}]"
        )
    print(
        f"[{label}] R={data['R']} g={data['g']} v={data['v']} h={data['h']}"
        f" t=[{data['t_start']},{data['t_end']}] causal={data['strictly_causal']}"
        f" dn={data['probes']['downstream']['first_cross']}"
        f" dose={data['probes']['downstream']['dose']}"
        f" E_end={data['E_excess_ball_end']}{sc_note} ({data['wall_sec']:.2f}s)",
        flush=True,
    )
    return data


def main():
    exe = sys.argv[1]
    out_path = Path(sys.argv[2])
    threads = int(sys.argv[3]) if len(sys.argv) > 3 else 32
    th_arg = ["--threads", str(threads)]

    out = {"schema": "pc-1289-rev1/1", "threads": threads}

    # 1. Equal-window uniform controls matching prem_R2_g* (t=[-32, 52], pad=48, h=0.10)
    unif_eq_prem = []
    for gv in [0.4, 2.0, 4.0, 12.0]:
        args = ["--R", "2", "--g", str(gv), "--v", "0.25", "--h", "0.10",
                "--pad_r", "48", "--pad_z", "48", "--t_end", "52", "--profile", "uniform"]
        if gv == 4.0:
            args += ["--dump_ts"]
        unif_eq_prem.append(run_case(exe, args + th_arg, f"unif_eqprem_R2_g{gv}"))
    out["unif_eq_prem_R2_t52"] = unif_eq_prem

    # 2. Equal-window coupling scan (R=2, v=0.25, h=0.10, pad=50, t=[-32, 56])
    g_eq_56 = []
    for gv in [0.1, 0.4, 1.0, 2.0, 4.0, 8.0, 12.0, 30.0, 100.0]:
        args = ["--R", "2", "--g", str(gv), "--v", "0.25", "--h", "0.10",
                "--pad_r", "50", "--pad_z", "50", "--t_end", "56", "--profile", "uniform"]
        g_eq_56.append(run_case(exe, args + th_arg, f"scan_eq56_g_{gv}"))
    out["coupling_g_eq56"] = g_eq_56

    # 3. Extended-interval asymmetric DMS with sign-aware field contours
    dms_long = [
        run_case(
            exe,
            ["--model", "dms", "--R", "2", "--g", "4", "--v", "0.25", "--h", "0.125",
             "--pad_r", "72", "--pad_z", "72", "--t_end", "120",
             "--dump_contour", "--dump_sign_contour", "--sign_contour_tmin", "48", "--sign_contour_dt", "4"] + th_arg,
            "dms_R2_g4_v025_t120",
        ),
        run_case(
            exe,
            ["--model", "dms", "--R", "2", "--g", "4", "--v", "0.25", "--h", "0.10",
             "--pad_r", "72", "--pad_z", "72", "--t_end", "120",
             "--dump_sign_contour", "--sign_contour_tmin", "52", "--sign_contour_dt", "8"] + th_arg,
            "dms_R2_g4_v025_t120_h010",
        ),
        run_case(
            exe,
            ["--model", "dms", "--R", "1.5", "--g", "0.5", "--v", "0.15", "--h", "0.125",
             "--pad_r", "48", "--pad_z", "48", "--t_end", "70",
             "--dump_sign_contour", "--sign_contour_tmin", "25", "--sign_contour_dt", "5"] + th_arg,
            "dms_R15_g05_v015_sign",
        ),
    ]
    out["dms_sign_contours"] = dms_long

    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"REV1_DONE wrote {out_path} ({out_path.stat().st_size} bytes)", flush=True)


if __name__ == "__main__":
    main()
