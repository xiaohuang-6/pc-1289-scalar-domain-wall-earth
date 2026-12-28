#!/usr/bin/env python3
"""Adversarial tamper test suite for PC-1289 (29 targeted mutations)."""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

assert __debug__ and sys.flags.optimize == 0, "Refusing python -O optimized mode"

ROOT = Path(__file__).resolve().parent


def run_tamper(name: str, mutator, expect_substr: str, use_opt: bool = False, py_optimize_env: bool = False) -> None:
    with tempfile.TemporaryDirectory() as td:
        work = Path(td) / "repo"
        shutil.copytree(ROOT, work, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
        mutator(work)
        cmd = ["python3", "-O", "verify.py"] if use_opt else (["python3", "verify.py"] if py_optimize_env else ["bash", "verify.sh"])
        env = os.environ.copy()
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        if py_optimize_env:
            env["PYTHONOPTIMIZE"] = "1"
        res = subprocess.run(cmd, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
        combined = res.stdout + "\n" + res.stderr
        if res.returncode == 0:
            raise AssertionError(f"TAMPER FAILED TO REJECT [{name}]: exit=0")
        if expect_substr not in combined:
            raise AssertionError(f"TAMPER WRONG ERROR [{name}]: expected {expect_substr!r}, got {combined[-400:]!r}")
        print(f"REJECTED_OK {name} ({expect_substr})")


def edit_json(path: Path, fn):
    data = json.loads(path.read_text(encoding="utf-8"))
    fn(data)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def main():
    tests = [
        ("01_refuse_python_O", lambda w: None, "REFUSE_OPT_MODE", True),
        ("02_manifest_bad_schema", lambda w: edit_json(w / "manifest.json", lambda m: m.update({"schema": "bad/0"})), "MANIFEST_SCHEMA_BAD", False),
        ("03_manifest_bad_problem", lambda w: edit_json(w / "manifest.json", lambda m: m.update({"problem": "PC-999999"})), "MANIFEST_PROBLEM_BAD", False),
        ("04_manifest_sha256_tamper", lambda w: (w / "README.md").write_text((w / "README.md").read_text(encoding="utf-8") + " ", encoding="utf-8"), "MANIFEST_SIZE_MISMATCH", False),
        ("05_manifest_same_size_flip", lambda w: (w / "README.md").write_bytes((w / "README.md").read_bytes().replace(b"a", b"b", 1)), "MANIFEST_SHA256_MISMATCH", False),
        ("06_certs_missing", lambda w: ((w / "manifest.json").unlink(), (w / "results_certs.json").unlink()), "MISSING_RESULTS_CERTS", False),
        ("07_certs_bad_dps", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c.update({"dps": 30}))), "CERTS_DPS_BAD", False),
        ("08_certs_bad_halfline", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem1_screening"].update({"exact_1d_halfline_g_ge_2": "1/g"}))), "THM1_HALFLINE_FORMULA_BAD", False),
        ("09_certs_bad_dfree", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem1_screening"].update({"arb80_D_free_v025": "7.7460000000000000000"}))), "THM1_DFREE_MISMATCH", False),
        ("10_certs_bad_stadnik_res", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem1_screening"].update({"stadnik_A9_A10_residual": "1,0"}))), "STADNIK_A9_A10_BAD", False),
        ("11_certs_bad_tcollapse", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem2_wetting_pinchoff"].update({"bubble_collapse_time_over_R0_arb80": "1.31200000000000000000000000"}))), "THM2_TCOLLAPSE_MISMATCH", False),
        ("12_certs_bad_contact", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem2_wetting_pinchoff"].update({"hard_sphere_contact_angle_deg": 45.0}))), "THM2_CONTACT_BAD", False),
        ("13_certs_bad_prem_rho", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem3_prem_mapping"].update({"prem_mean_rho_gcm3": 6.0}))), "THM3_PREM_RHO_BAD", False),
        ("14_audit_missing", lambda w: ((w / "manifest.json").unlink(), (w / "results_audit.json").unlink()), "MISSING_RESULTS_AUDIT", False),
        ("15_audit_bad_category", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_audit.json", lambda a: a["papers"]["dms_2022"][0].update({"category": "assumed"}))), "AUDIT_CAT_BAD", False),
        ("16_audit_strip_computed", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_audit.json", lambda a: a["papers"]["dms_2022"][0].pop("computed"))), "AUDIT_MISSING_COMPUTED", False),
        ("17_pde_missing", lambda w: ((w / "manifest.json").unlink(), (w / "results_pde.json").unlink()), "MISSING_RESULTS_PDE", False),
        ("18_pde_non_causal", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_pde.json", lambda d: d["suites"]["A_convergence"]["R2_g4_v0.25"]["runs"][0].update({"strictly_causal": False}))), "PDE_NOT_CAUSAL", False),
        ("19_pde_rich_tamper", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_pde.json", lambda d: d["suites"]["A_convergence"]["R4_g4_v0.25"]["richardson_downstream"].update({"f_extrap": 42.94}))), "PDE_RICH_MISMATCH", False),
        ("20_pde_free_u_tamper", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_pde.json", lambda d: d["suites"]["B_controls"]["free_g0_exact"].update({"free_test_max_u": 1e-3}))), "CTRL_FREE_U_NONZERO", False),
        ("21_pde_live_mismatch", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_pde.json", lambda d: d["suites"]["A_convergence"]["R2_g4_v0.25"]["runs"][0]["probes"]["downstream"].update({"first_cross": 19.5}))), "LIVE_PDE_MISMATCH", False),
        ("22_pde_remnant_fail", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_pde.json", lambda d: d["suites"]["E_remnants"][0].update({"E_excess_ball_end": 50.0}))), "REM_NOT_DECAYED", False),
        ("23_refuse_PYTHONOPTIMIZE", lambda w: None, "REFUSE_OPT_MODE", False),
        ("24_rev1_missing", lambda w: ((w / "manifest.json").unlink(), (w / "results_rev1.json").unlink()), "MISSING_RESULTS_REV1", False),
        ("25_rev1_window_mismatch", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_rev1.json", lambda r: r["unif_eq_prem_R2_t52"][0].update({"t_end": 48.0}))), "REV1_WINDOW_MISMATCH", False),
        ("26_rev1_dms_core_tamper", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_rev1.json", lambda r: next(x for x in r["dms_sign_contours"] if x["label"] == "dms_R2_g4_v025_t120")["sign_contours"][-1].update({"core_09R_max_a": 0.5}))), "REV1_DMS_CORE_NOT_NEG", False),
        ("27_certs_catenoid_lr6_tamper", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: next(x for x in c["theorem2_wetting_pinchoff"]["catenoid_saddle_node_table"] if x["L_over_R"] == 6.0).update({"z_crit_over_R": 2.10}))), "THM2_CATENOID_LR6_BAD", False),
        ("28_certs_dms_old_energy_tamper", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: next(x for x in c["theorem2_wetting_pinchoff"]["dms_static_solutions"] if x["R"] == 2.0).update({"E_ball_Rplus4": 94.961}))), "THM2_DMS_STAT_24_BAD", False),
        ("29_certs_joint_limit_tamper", lambda w: ((w / "manifest.json").unlink(), edit_json(w / "results_certs.json", lambda c: c["theorem1_screening"]["joint_limit_nonlinear_check"][-1].update({"rem_over_e1_sq": 1.0}))), "THM1_JOINT_LIMIT_BAD", False),
    ]
    for name, mut, substr, opt in tests:
        run_tamper(name, mut, substr, opt, py_optimize_env=(name == "23_refuse_PYTHONOPTIMIZE"))
    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
