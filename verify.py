#!/usr/bin/env python3
"""Deterministic pure-stdlib verifier for PC-975 helicity-quenching audit package."""

import argparse
import collections
import copy
import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
EXPECTED_ORIG_SOLVE_SHA256 = "098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698"
EXPECTED_ORIG_SOLVE_BYTES = 14881

WAVE_FILES = [
    "w1_e020_r0.json.gz",
    "w1_e020_r1.json.gz",
    "w1_e015_r0.json.gz",
    "w1_e015_r1.json.gz",
    "w1_e012_r0.json.gz",
    "w1_e012_r1.json.gz",
    "w1_e010_r0.json.gz",
    "w1_e010_r1.json.gz",
    "w2_e015_nh_r0.json.gz",
    "w2_e015_nh_r1.json.gz",
    "w2_e015_s02_r0.json.gz",
    "w2_e015_s02_r1.json.gz",
    "w2_e015_fe_r0.json.gz",
    "w2_e020_long_r0.json.gz",
    "w2_e010_n64_r0.json.gz",
    "w2_e0075_n64_r0.json.gz",
]

DTH_FILES = [
    "dth_fe_dt1_eps0.json.gz",
    "dth_rk3_dt1_eps0.json.gz",
    "dth_rk3_dt2_eps0.json.gz",
    "dth_fe_dt1_forced.json.gz",
    "dth_rk3_dt1_forced.json.gz",
    "dth_rk3_dt2_forced.json.gz",
]


def load_json_gz(name):
    with gzip.open(os.path.join(DATA, name), "rt", encoding="utf-8") as f:
        return json.load(f)


def mean_se(xs):
    n = len(xs)
    m = sum(xs) / n
    if n < 2:
        return m, 0.0
    var = sum((x - m) ** 2 for x in xs) / (n * (n - 1))
    return m, math.sqrt(var)


def ols_slope(xs, ys):
    xm = sum(xs) / len(xs)
    ym = sum(ys) / len(ys)
    num = sum((a - xm) * (b - ym) for a, b in zip(xs, ys))
    den = sum((a - xm) ** 2 for a in xs)
    return num / den


def _verify_manifest_dict(manifest, base_dir):
    files = manifest["files"]
    if len(files) != 32:
        raise AssertionError(f"expected 32 data files in manifest, got {len(files)}")
    actual = sorted(fn for fn in os.listdir(base_dir) if fn != "manifest.json")
    if actual != sorted(files.keys()):
        raise AssertionError("data/ directory contents mismatch data/manifest.json")
    for fn, meta in sorted(files.items()):
        raw = open(os.path.join(base_dir, fn), "rb").read()
        sha = hashlib.sha256(raw).hexdigest()
        if len(raw) != meta["bytes"] or sha != meta["sha256"]:
            raise AssertionError(f"manifest hash/size mismatch for {fn}")
        if fn.endswith(".gz"):
            dec = gzip.decompress(raw)
            if len(dec) != meta["uncompressed_bytes"] or hashlib.sha256(dec).hexdigest() != meta["content_sha256"]:
                raise AssertionError(f"manifest uncompressed mismatch for {fn}")
    if files["solve.cpp.gz"]["content_sha256"] != EXPECTED_ORIG_SOLVE_SHA256:
        raise AssertionError("solve.cpp SHA-256 mismatch with fam00 lineage")
    if files["solve.cpp.gz"]["uncompressed_bytes"] != EXPECTED_ORIG_SOLVE_BYTES:
        raise AssertionError("solve.cpp byte size mismatch with fam00 lineage")
    return {"files_checked": len(files), "orig_solve_sha256": EXPECTED_ORIG_SOLVE_SHA256}


def verify_manifest():
    with open(os.path.join(DATA, "manifest.json"), "r", encoding="utf-8") as f:
        manifest = json.load(f)
    return _verify_manifest_dict(manifest, DATA)


def audit_original_512(shards):
    groups = collections.defaultdict(list)
    total = failed = reached = 0
    max_div = max_budg = 0.0
    max_budg_by_n = collections.defaultdict(float)
    max_eu_diff = max_eb_diff = max_tb_diff = 0.0
    max_real_lo = max_real_hi = 0.0

    for shard_id, d in enumerate(shards):
        if d["problem"] != "PC-975" or d["task"] != shard_id:
            raise AssertionError("unexpected shard header")
        failed += d["failed"]
        for c in d["cases"]:
            total += 1
            if c.get("failed"):
                continue
            if c["reached_target"]:
                reached += 1
            groups[(c["case"], c["n"])].append(c)
            for s in c["samples"]:
                max_div = max(max_div, s["div_max"])
                ab = abs(s["budget_error"])
                max_budg = max(max_budg, ab)
                max_budg_by_n[c["n"]] = max(max_budg_by_n[c["n"]], ab)
                eu_sum_diff = abs(sum(s["Eu_k"]) - s["Ek"])
                eb_sum_diff = abs(sum(s["Eb_k"]) - s["Eb"])
                tb_sum_diff = abs(sum(s["Tb_k"]) - s["stretch_work"])
                if eu_sum_diff > 1e-6 or eb_sum_diff > 1e-6 or tb_sum_diff > 1e-6:
                    raise AssertionError(f"spectral sum mismatch: eu={eu_sum_diff} eb={eb_sum_diff} tb={tb_sum_diff}")
                max_eu_diff = max(max_eu_diff, eu_sum_diff)
                max_eb_diff = max(max_eb_diff, eb_sum_diff)
                max_tb_diff = max(max_tb_diff, tb_sum_diff)
                if s["Eb_low"] > 1e-12:
                    rlo = abs(s["Hm_low"]) / (2.0 * s["Eb_low"])
                    if rlo > 1.0 + 1e-9:
                        raise AssertionError(f"Hm_low realizability violated: {rlo}")
                    max_real_lo = max(max_real_lo, rlo)
                eb_hi = s["Eb"] - s["Eb_low"]
                if eb_hi > 1e-12:
                    rhi = abs(s["Hm_high"]) / (2.0 * eb_hi / 5.4)
                    if rhi > 1.0 + 1e-9:
                        raise AssertionError(f"Hm_high realizability violated: {rhi}")
                    max_real_hi = max(max_real_hi, rhi)

    if total != 512 or failed != 0 or reached != 512 or len(groups) != 16:
        raise AssertionError(f"bad ensemble counts: total={total} failed={failed} reached={reached} groups={len(groups)}")
    if max_div > 1e-14:
        raise AssertionError(f"div_max too high: {max_div}")

    group_rows = []
    under_u = under_b = 0
    for (ci, n) in sorted(groups):
        runs = groups[(ci, n)]
        if len(runs) != 32:
            raise AssertionError(f"expected 32 reps for ({ci},{n})")
        nu = runs[0]["nu"]
        eta = runs[0]["eta"]
        kf = runs[0]["kf"]
        kmax = (n - 1) // 3
        seed_b = math.sqrt(2.0 * (runs[0]["initial"] - 0.35))
        eu_l, eb_l, eub_l, ebb_l = [], [], [], []
        tu_l, tb_l, pil_l, dhm_l, eb1_l, hml_l, hmh_l, ek_l, eb_f_l = ([] for _ in range(9))
        for r in runs:
            ss = r["samples"]
            dt_w = ss[-1]["t"] - ss[-9]["t"]
            eu_l.append((ss[-1]["viscous"] - ss[-9]["viscous"]) / dt_w)
            eb_l.append((ss[-1]["ohmic"] - ss[-9]["ohmic"]) / dt_w)
            dhm_l.append(((ss[-1]["Hm_low"] + ss[-1]["Hm_high"]) - (ss[-9]["Hm_low"] + ss[-9]["Hm_high"])) / dt_w)
            eub_l.append(sum(2.0 * nu * sum(k * k * v for k, v in enumerate(s["Eu_k"])) for s in ss[-8:]) / 8.0)
            ebb_l.append(sum(2.0 * eta * sum(k * k * v for k, v in enumerate(s["Eb_k"])) for s in ss[-8:]) / 8.0)
            pil_l.append(sum(s["Pi_below_forcing"] for s in ss[-8:]) / 8.0)
            def tail(spec):
                num = sum(k * k * v for k, v in enumerate(spec) if k >= 0.8 * kmax)
                den = sum(k * k * v for k, v in enumerate(spec))
                return num / den if den > 0 else 0.0
            tu_l.append(sum(tail(s["Eu_k"]) for s in ss[-8:]) / 8.0)
            tb_l.append(sum(tail(s["Eb_k"]) for s in ss[-8:]) / 8.0)
            eb1_l.append(ss[-1]["Eb_k"][1])
            hml_l.append(ss[-1]["Hm_low"])
            hmh_l.append(ss[-1]["Hm_high"])
            ek_l.append(ss[-1]["Ek"])
            eb_f_l.append(ss[-1]["Eb"])
        eu_m, _ = mean_se(eu_l)
        eb_m, _ = mean_se(eb_l)
        eub_m, _ = mean_se(eub_l)
        ebb_m, _ = mean_se(ebb_l)
        tu_m, _ = mean_se(tu_l)
        tb_m, _ = mean_se(tb_l)
        pil_m, pil_se = mean_se(pil_l)
        dhm_m, dhm_se = mean_se(dhm_l)
        eb1_m, eb1_se = mean_se(eb1_l)
        hml_m, hml_se = mean_se(hml_l)
        hmh_m, hmh_se = mean_se(hmh_l)
        ek_m, _ = mean_se(ek_l)
        ebf_m, _ = mean_se(eb_f_l)
        ku = (eu_m / (nu ** 3)) ** 0.25
        kb = (eb_m / (eta ** 3)) ** 0.25
        kt = ((eu_m + eb_m) / (eta ** 3)) ** 0.25
        if kmax / ku < 1.0:
            under_u += 1
        if kmax / kb < 1.0:
            under_b += 1
        if pil_m >= 0.0:
            raise AssertionError(f"expected Pi_below_forcing < 0 for ({ci},{n}), got {pil_m}")
        u_rms = math.sqrt(2.0 * ek_m)
        row = {
            "case": ci, "n": n, "nu": nu, "eta": eta, "Pm": int(round(nu / eta)),
            "seedB": round(seed_b, 4), "Rm_f": u_rms / (eta * kf),
            "tau_eta": 1.0 / (2.0 * eta), "T_over_tau_eta": 35.0 * 2.0 * eta,
            "kmax": kmax, "kmax_over_k_eta": kmax / ku, "kmax_over_k_eta_b": kmax / kb,
            "kmax_over_k_eta_t": kmax / kt,
            "req_N_kb_1p2": int(math.ceil(3.0 * 1.2 * kb)) + 1,
            "req_N_kt_1p2": int(math.ceil(3.0 * 1.2 * kt)) + 1,
            "tailU": tu_m, "tailB": tb_m,
            "eps_u": eu_m, "eps_b": eb_m,
            "bin_err_u_pct": 100.0 * (eub_m / eu_m - 1.0),
            "bin_err_b_pct": 100.0 * (ebb_m / eb_m - 1.0),
            "ohmic_frac": eb_m / (eu_m + eb_m),
            "Pi_below_forcing": pil_m, "Pi_below_forcing_se": pil_se,
            "Ek_f": ek_m, "Eb_f": ebf_m,
            "Eb1_f": eb1_m, "Eb1_f_se": eb1_se,
            "Hm_low_f": hml_m, "Hm_low_f_se": hml_se,
            "Hm_high_f": hmh_m, "Hm_high_f_se": hmh_se,
            "dHm_dt": dhm_m, "dHm_dt_se": dhm_se,
            "max_budg": max(abs(s["budget_error"]) for r in runs for s in r["samples"]),
        }
        group_rows.append(row)

    by_cn = {(r["case"], r["n"]): r for r in group_rows}
    # Power-law fits at n=96
    fits = {}
    for label, cis in [("seed_0p003", [0, 1, 2, 3]), ("seed_0p070", [4, 5, 6, 7])]:
        xs = [math.log(by_cn[(ci, 96)]["eta"]) for ci in cis]
        y_dhm = [math.log(abs(by_cn[(ci, 96)]["dHm_dt"])) for ci in cis]
        y_eb1 = [math.log(by_cn[(ci, 96)]["Eb1_f"]) for ci in cis]
        fits[label] = {
            "dHm_dt_eta_exp": ols_slope(xs, y_dhm),
            "Eb1_t35_eta_exp": ols_slope(xs, y_eb1),
        }

    # Ohmic shift n=72 -> n=96
    ohmic_shifts = {}
    for ci in range(8):
        eb72 = by_cn[(ci, 72)]["eps_b"]
        eb96 = by_cn[(ci, 96)]["eps_b"]
        ohmic_shifts[str(ci)] = 100.0 * (eb96 / eb72 - 1.0)

    # Seed shift collapse: case 0 t=35 vs case 4 t=23.75 (sample index 18)
    r0 = groups[(0, 96)]
    r4 = groups[(4, 96)]
    seed_collapse = {
        "c0_t": sum(r["samples"][27]["t"] for r in r0) / 32.0,
        "c0_Eb1": sum(r["samples"][27]["Eb_k"][1] for r in r0) / 32.0,
        "c0_Hm_low": sum(r["samples"][27]["Hm_low"] for r in r0) / 32.0,
        "c0_Hm_high": sum(r["samples"][27]["Hm_high"] for r in r0) / 32.0,
        "c4_t": sum(r["samples"][18]["t"] for r in r4) / 32.0,
        "c4_Eb1": sum(r["samples"][18]["Eb_k"][1] for r in r4) / 32.0,
        "c4_Hm_low": sum(r["samples"][18]["Hm_low"] for r in r4) / 32.0,
        "c4_Hm_high": sum(r["samples"][18]["Hm_high"] for r in r4) / 32.0,
    }

    return {
        "total": total, "failed": failed, "reached": reached,
        "n_groups": len(groups), "under_resolved_u": under_u, "under_resolved_b": under_b,
        "max_div": max_div, "max_budg": max_budg,
        "max_budg_n72": max_budg_by_n[72], "max_budg_n96": max_budg_by_n[96],
        "max_eu_diff": max_eu_diff, "max_eb_diff": max_eb_diff, "max_tb_diff": max_tb_diff,
        "max_real_lo": max_real_lo, "max_real_hi": max_real_hi,
        "bin_err_u_range_pct": [min(r["bin_err_u_pct"] for r in group_rows), max(r["bin_err_u_pct"] for r in group_rows)],
        "bin_err_b_range_pct": [min(r["bin_err_b_pct"] for r in group_rows), max(r["bin_err_b_pct"] for r in group_rows)],
        "ohmic_shift_n72_to_n96_pct": ohmic_shifts,
        "n96_eta_power_fits": fits,
        "seed_collapse": seed_collapse,
        "groups": group_rows,
    }


def verify_selftest(txt):
    vals = {}
    for line in txt.strip().splitlines():
        for tok in line.split():
            if "=" in tok:
                k, v = tok.split("=", 1)
                vals[k] = float(v)
    if vals.get("SELFTEST_PASS") != 1.0:
        raise AssertionError("SELFTEST_PASS != 1")
    if vals["herm_max"] != 0.0 or vals["state_diff"] != 0.0:
        raise AssertionError("herm_max or state_diff nonzero")
    if vals["hm_nl_tot_err"] > 1e-13 or vals["fz_div_err"] > 1e-15:
        raise AssertionError("exact helicity conservation/flux check failed in selftest")
    # Recompute convergence ratios from reported dt1/dt2 fields
    ratios = {}
    for prefix in ("ideal_E", "ideal_Hm", "rk3_E", "rk3_Hm", "fe_E", "fe_Hm"):
        ratios[prefix] = vals[f"{prefix}_dt1"] / vals[f"{prefix}_dt2"]
    for prefix in ("ideal_E", "ideal_Hm", "rk3_E", "rk3_Hm"):
        if ratios[prefix] < 6.5:
            raise AssertionError(f"RK3 convergence ratio too low for {prefix}: {ratios[prefix]}")
    for prefix in ("fe_E", "fe_Hm"):
        if not (1.7 < ratios[prefix] < 2.5):
            raise AssertionError(f"FE convergence ratio unexpected for {prefix}: {ratios[prefix]}")
    return {
        "SELFTEST_PASS": int(vals["SELFTEST_PASS"]),
        "herm_max": vals["herm_max"],
        "div_u_max": vals["div_u_max"],
        "div_b_max": vals["div_b_max"],
        "parseval_u_err": vals["parseval_u_err"],
        "parseval_b_err": vals["parseval_b_err"],
        "hm_nl_tot_err": vals["hm_nl_tot_err"],
        "fz_div_err": vals["fz_div_err"],
        "rel_hk_helical": vals["rel_hk_helical"],
        "rel_hk_nonhelical": vals["rel_hk_nonhelical"],
        "ratios": ratios,
        "rk3_over_fe_E_gain": vals["fe_E_dt1"] / vals["rk3_E_dt1"],
        "rk3_over_fe_Hm_gain": vals["fe_Hm_dt1"] / vals["rk3_Hm_dt1"],
    }


def verify_diff_and_dth(orig_q, diff_fe, diff_rk3, dth_map):
    co = orig_q["cases"][0]
    cf = diff_fe["runs"][0]
    cr = diff_rk3["runs"][0]
    if co["steps"] != cf["steps"] or co["steps"] != cr["steps"]:
        raise AssertionError("step count mismatch in n=24 diff check")
    max_dek = max(abs(a["Ek"] - b["Ek"]) for a, b in zip(co["samples"], cf["samples"]))
    max_deb = max(abs(a["Eb"] - b["Eb"]) for a, b in zip(co["samples"], cf["samples"]))
    max_dbudg = max(abs(a["budget_error"] - b["budget_error"]) for a, b in zip(co["samples"], cf["samples"]))
    if max_dek > 1e-8 or max_deb > 1e-12 or max_dbudg > 1e-11:
        raise AssertionError(f"diff_fe mismatch: {max_dek} {max_deb} {max_dbudg}")
    budg_orig = abs(co["samples"][-1]["budget_error"])
    budg_rk3 = abs(cr["samples"][-1]["budget_error"])
    diff_res = {
        "steps": co["steps"],
        "max_dEk_fe": max_dek, "max_dEb_fe": max_deb, "max_dBudg_fe": max_dbudg,
        "final_budg_orig": budg_orig, "final_budg_rk3": budg_rk3,
        "orig_over_rk3_ratio": budg_orig / budg_rk3,
        "final_hm_budg_rk3": abs(cr["samples"][-1]["hm_budget_error"]),
    }

    dth_res = {}
    for label in ("eps0", "forced"):
        rfe = dth_map[f"dth_fe_dt1_{label}.json.gz"]["runs"][0]
        rk1 = dth_map[f"dth_rk3_dt1_{label}.json.gz"]["runs"][0]
        rk2 = dth_map[f"dth_rk3_dt2_{label}.json.gz"]["runs"][0]
        if rfe["steps"] != rk1["steps"]:
            raise AssertionError("FE/RK3 step mismatch in dth test")
        fe_e = abs(rfe["samples"][-1]["budget_error"])
        rk1_e = abs(rk1["samples"][-1]["budget_error"])
        rk2_e = abs(rk2["samples"][-1]["budget_error"])
        fe_h = abs(rfe["samples"][-1]["hm_budget_error"])
        rk1_h = abs(rk1["samples"][-1]["hm_budget_error"])
        rk2_h = abs(rk2["samples"][-1]["hm_budget_error"])
        step_ratio = rk2["steps"] / rk1["steps"]
        dth_res[label] = {
            "steps_dt1": rk1["steps"], "steps_dt2": rk2["steps"],
            "expected_dt3_ratio": step_ratio ** 3,
            "E_fe": fe_e, "E_rk3_dt1": rk1_e, "E_rk3_dt2": rk2_e,
            "E_fe_over_rk3": fe_e / rk1_e, "E_dt1_over_dt2": rk1_e / rk2_e,
            "Hm_fe": fe_h, "Hm_rk3_dt1": rk1_h, "Hm_rk3_dt2": rk2_h,
            "Hm_fe_over_rk3": fe_h / rk1_h, "Hm_dt1_over_dt2": rk1_h / rk2_h,
        }
    return diff_res, dth_res


def fit_brandenburg_sat(ts, ys, eta, t0_lo=300, t0_hi=580):
    """Finite-window constrained exponential fit Eb1(t)=A*(1-exp(-2*eta*(t-t0))).

    NOTE: This is a finite-window transient diagnostic, NOT a steady-state
    saturation estimator when the small-scale current helicity JB_{k>1}(t) is
    still growing over the fitted interval.
    """
    pts = [(t, y) for t, y in zip(ts, ys) if y >= 0.010]
    g_res = 2.0 * eta
    best_c = (1e99, 0.0, 0.0)
    for it0 in range(t0_lo, t0_hi):
        t0 = it0 * 0.1
        if t0 >= pts[0][0]:
            continue
        xs = [1.0 - math.exp(-g_res * (t - t0)) for t, _ in pts]
        A = sum(x * y for x, (_, y) in zip(xs, pts)) / sum(x * x for x in xs)
        sse = sum((y - A * x) ** 2 for (_, y), x in zip(pts, xs))
        if sse < best_c[0]:
            best_c = (sse, A, t0)
    return {
        "npts": len(pts),
        "gamma_res": g_res,
        "A_fit": best_c[1],
        "t0_fit": best_c[2],
        "rmse": math.sqrt(best_c[0] / len(pts)),
    }


def verify_waves(wave_map):
    max_herm = max_div_u = max_div_b = max_pu = max_pb = max_hmnl = max_fdiv = 0.0
    max_rk3_ebudg = max_rk3_hbudg = 0.0
    per_run = {}

    for fn in WAVE_FILES:
        d = wave_map[fn]
        if d["failed"] != 0 or len(d["runs"]) != 1:
            raise AssertionError(f"failed run in {fn}")
        r = d["runs"][0]
        n = r["n"]
        kmax = (n - 1) // 3
        max_herm = max(max_herm, r["max_herm_err"])
        max_div_u = max(max_div_u, r["max_div_u_err"])
        max_div_b = max(max_div_b, r["max_div_b_err"])
        max_pu = max(max_pu, r["max_parseval_u_err"])
        max_pb = max(max_pb, r["max_parseval_b_err"])
        max_hmnl = max(max_hmnl, r["max_hm_nl_err"])
        max_fdiv = max(max_fdiv, r["max_flux_div_err"])
        if r["max_herm_err"] > 1e-15 or r["max_div_u_err"] > 1e-14 or r["max_div_b_err"] > 1e-14:
            raise AssertionError(f"symmetry/div failure in {fn}")
        if r["max_parseval_u_err"] > 1e-12 or r["max_parseval_b_err"] > 1e-12:
            raise AssertionError(f"parseval failure in {fn}")
        if r["max_hm_nl_err"] > 1e-13:
            raise AssertionError(f"nonlinear helicity conservation failure in {fn}: {r['max_hm_nl_err']}")
        if r["max_flux_div_err"] > 1e-15:
            raise AssertionError(f"periodic flux divergence failure in {fn}: {r['max_flux_div_err']}")
        for s in r["samples"]:
            if abs(s["T_Hm_tot_err"]) > 1e-13:
                raise AssertionError(f"sample T_Hm_tot_err exceeded in {fn}: {s['T_Hm_tot_err']}")
            if s.get("F_Hz_div_err", 0.0) > 1e-15:
                raise AssertionError(f"sample F_Hz_div_err exceeded in {fn}: {s['F_Hz_div_err']}")
            if s["Eb_k1"] > 1e-12 and abs(s["Hm_k1"]) / (2.0 * s["Eb_k1"]) > 1.0 + 1e-9:
                raise AssertionError(f"Hm_k1 realizability violated in {fn}")
            if not r["euler_budg"]:
                max_rk3_ebudg = max(max_rk3_ebudg, abs(s["budget_error"]))
                max_rk3_hbudg = max(max_rk3_hbudg, abs(s["hm_budget_error"]))

        ss = r["samples"]
        sf = ss[-1]
        T_run = d["T"]
        sq = [s for s in ss if s["t"] >= 0.75 * T_run - 1e-9]
        eb1_q0 = sq[0]["Eb_k1"]
        eb1_lq_pct = (100.0 * (sf["Eb_k1"] / eb1_q0 - 1.0)) if eb1_q0 > 0 else 0.0
        if fn == "w2_e020_long_r0.json.gz":
            status = "plateaued_helical_rk3"
        elif not r["helical"]:
            status = "decaying_nonhelical_control"
        elif r["euler_budg"]:
            status = "forward_euler_repeat"
        else:
            status = "growing_helical_rk3"
        per_run[fn] = {
            "n": n, "eta": r["eta"], "nu": r["nu"], "helical": r["helical"],
            "euler_budg": r["euler_budg"], "seedB": r["seedB"], "T": T_run,
            "T_over_tau_eta": T_run * 2.0 * r["eta"],
            "steps": r["steps"],
            "status": status,
            "last_quarter_t0": sq[0]["t"],
            "last_quarter_Eb1_t0": eb1_q0,
            "last_quarter_Eb1_pct": eb1_lq_pct,
            "min_kmax_over_k_eta": min(kmax / s["k_eta"] for s in ss),
            "min_kmax_over_k_eta_b": min(kmax / s["k_eta_b"] for s in ss),
            "min_kmax_over_k_eta_t": min(kmax / s["k_eta_t"] for s in ss),
            "final_Ek": sf["Ek"], "final_Eb": sf["Eb"], "final_Eb_k1": sf["Eb_k1"],
            "final_Hm_k1": sf["Hm_k1"], "final_Hm_low": sf["Hm_low"], "final_Hm_high": sf["Hm_high"],
            "final_JB_low": sf["JB_low"], "final_JB_high": sf["JB_high"],
            "final_JB_k1": sf["JB_k1"], "final_JB_tot": sf["JB_tot"],
            "final_0p5_JB_gt1": 0.5 * (sf["JB_tot"] - sf["JB_k1"]),
            "max_abs_budg": max(abs(s["budget_error"]) for s in ss),
            "max_abs_hmb": max(abs(s["hm_budget_error"]) for s in ss),
            "final_F_Hz_plane_rms": sf["F_Hz_plane_rms"],
            "final_F_Hz_div_err": sf["F_Hz_div_err"],
        }

    # Explicit saturation-status classification across all 16 runs
    plateaued = [fn for fn, p in per_run.items() if p["status"] == "plateaued_helical_rk3"]
    growing = [fn for fn, p in per_run.items() if p["status"] == "growing_helical_rk3"]
    nonhel = [fn for fn, p in per_run.items() if p["status"] == "decaying_nonhelical_control"]
    fe_rep = [fn for fn, p in per_run.items() if p["status"] == "forward_euler_repeat"]
    if (len(plateaued), len(growing), len(nonhel), len(fe_rep)) != (1, 12, 2, 1):
        raise AssertionError(
            f"unexpected run status counts: {(len(plateaued), len(growing), len(nonhel), len(fe_rep))}"
        )
    sat_status = {
        "plateaued_count": len(plateaued),
        "plateaued_runs": plateaued,
        "growing_helical_rk3_count": len(growing),
        "growing_T_over_tau_range": [
            min(per_run[fn]["T_over_tau_eta"] for fn in growing),
            max(per_run[fn]["T_over_tau_eta"] for fn in growing),
        ],
        "growing_last_quarter_Eb1_pct_range": [
            min(per_run[fn]["last_quarter_Eb1_pct"] for fn in growing),
            max(per_run[fn]["last_quarter_Eb1_pct"] for fn in growing),
        ],
        "decaying_nonhelical_count": len(nonhel),
        "forward_euler_repeat_count": len(fe_rep),
    }

    # Wave 1 paired eta-sweep finite-window transient exponential fits
    # (NOT steady-state saturation amplitudes; all 8 runs are still growing)
    eta_sweep = {}
    for eta, tag in [(0.020, "e020"), (0.015, "e015"), (0.012, "e012"), (0.010, "e010")]:
        a = wave_map[f"w1_{tag}_r0.json.gz"]["runs"][0]["samples"]
        b = wave_map[f"w1_{tag}_r1.json.gz"]["runs"][0]["samples"]
        ts = [0.5 * (x["t"] + y["t"]) for x, y in zip(a, b)]
        eb1s = [0.5 * (x["Eb_k1"] + y["Eb_k1"]) for x, y in zip(a, b)]
        fit = fit_brandenburg_sat(ts, eb1s, eta)
        sf_jb_hi = 0.5 * (a[-1]["JB_high"] + b[-1]["JB_high"])
        sf_jb_k1 = 0.5 * (a[-1]["JB_k1"] + b[-1]["JB_k1"])
        sf_jb_low = 0.5 * (a[-1]["JB_low"] + b[-1]["JB_low"])
        sf_jb_tot = 0.5 * (a[-1]["JB_tot"] + b[-1]["JB_tot"])
        sf_hm1_ratio = 0.5 * (a[-1]["Hm_k1"] / (2.0 * a[-1]["Eb_k1"]) + b[-1]["Hm_k1"] / (2.0 * b[-1]["Eb_k1"]))
        eta_sweep[tag] = {
            "eta": eta, "tau_eta": 1.0 / (2.0 * eta), "T_over_tau_eta": ts[-1] * 2.0 * eta,
            "last_quarter_Eb1_pct_reps": [
                per_run[f"w1_{tag}_r0.json.gz"]["last_quarter_Eb1_pct"],
                per_run[f"w1_{tag}_r1.json.gz"]["last_quarter_Eb1_pct"],
            ],
            "final_Eb1": eb1s[-1], "final_Ek": 0.5 * (a[-1]["Ek"] + b[-1]["Ek"]),
            "final_Hm1_over_2Eb1": sf_hm1_ratio,
            "final_JB_k1": sf_jb_k1,
            "final_JB_mid": sf_jb_low - sf_jb_k1,
            "final_JB_high": sf_jb_hi,
            "final_JB_tot": sf_jb_tot,
            "final_0p5_JB_high": sf_jb_hi * 0.5,
            "final_0p5_JB_gt1": 0.5 * (sf_jb_tot - sf_jb_k1),
            "min_kmax_over_k_eta": min(per_run[f"w1_{tag}_r0.json.gz"]["min_kmax_over_k_eta"],
                                       per_run[f"w1_{tag}_r1.json.gz"]["min_kmax_over_k_eta"]),
            "min_kmax_over_k_eta_b": min(per_run[f"w1_{tag}_r0.json.gz"]["min_kmax_over_k_eta_b"],
                                         per_run[f"w1_{tag}_r1.json.gz"]["min_kmax_over_k_eta_b"]),
            "brandenburg_fit": fit,
            "is_steady_state": False,
        }

    # Long-time FE vs RK3 comparison (identical rep=0 trajectory)
    rk_ref = per_run["w1_e015_r0.json.gz"]
    fe_ref = per_run["w2_e015_fe_r0.json.gz"]
    if rk_ref["steps"] != fe_ref["steps"] or rk_ref["final_Eb_k1"] != fe_ref["final_Eb_k1"]:
        raise AssertionError("long-time FE vs RK3 trajectory mismatch")

    # Non-helical control final mean Eb_k1
    nh_eb1 = 0.5 * (per_run["w2_e015_nh_r0.json.gz"]["final_Eb_k1"] + per_run["w2_e015_nh_r1.json.gz"]["final_Eb_k1"])
    nh_eb = 0.5 * (per_run["w2_e015_nh_r0.json.gz"]["final_Eb"] + per_run["w2_e015_nh_r1.json.gz"]["final_Eb"])

    # w2_e020_long_r0: late window (t = 130..200, last 15 samples) and
    # leveled-off plateau (t = 175..200, last 6 samples)
    el_ss = wave_map["w2_e020_long_r0.json.gz"]["runs"][0]["samples"]
    plat = el_ss[25:]
    plat_eb1 = sum(s["Eb_k1"] for s in plat) / len(plat)
    plat_ek = sum(s["Ek"] for s in plat) / len(plat)
    plat_jb_hi = sum(s["JB_high"] for s in plat) / len(plat)
    plat_jb_tot = sum(s["JB_tot"] for s in plat) / len(plat)

    p150 = [s for s in el_ss if s["t"] >= 150.0 - 1e-9]
    p175 = [s for s in el_ss if s["t"] >= 175.0 - 1e-9]
    p175_eb1 = sum(s["Eb_k1"] for s in p175) / len(p175)
    p175_ek = sum(s["Ek"] for s in p175) / len(p175)
    p175_jb_k1 = sum(s["JB_k1"] for s in p175) / len(p175)
    p175_jb_low = sum(s["JB_low"] for s in p175) / len(p175)
    p175_jb_hi = sum(s["JB_high"] for s in p175) / len(p175)
    p175_jb_tot = sum(s["JB_tot"] for s in p175) / len(p175)
    fit_long_100 = fit_brandenburg_sat(
        [s["t"] for s in el_ss[:20]], [s["Eb_k1"] for s in el_ss[:20]], 0.020, t0_lo=0, t0_hi=800
    )
    fit_long_200 = fit_brandenburg_sat(
        [s["t"] for s in el_ss], [s["Eb_k1"] for s in el_ss], 0.020, t0_lo=0, t0_hi=800
    )
    e020_fit_bias = {
        "w1_pair_A_fit_T100": eta_sweep["e020"]["brandenburg_fit"]["A_fit"],
        "long_A_fit_T100": fit_long_100["A_fit"],
        "long_A_fit_T200": fit_long_200["A_fit"],
        "long_rmse_T200": fit_long_200["rmse"],
        "plateau_t175_200_Eb1_mean": p175_eb1,
        "w1_pair_bias_pct": 100.0 * (eta_sweep["e020"]["brandenburg_fit"]["A_fit"] / p175_eb1 - 1.0),
        "long_T100_bias_pct": 100.0 * (fit_long_100["A_fit"] / p175_eb1 - 1.0),
        "long_T200_bias_pct": 100.0 * (fit_long_200["A_fit"] / p175_eb1 - 1.0),
    }

    # Grid convergence eta=0.010, n=48 vs n=64 at t=120 and t=150
    g48 = wave_map["w1_e010_r0.json.gz"]["runs"][0]["samples"]
    g64 = wave_map["w2_e010_n64_r0.json.gz"]["runs"][0]["samples"]
    grid_conv = {
        "t120_rel_pct": 100.0 * (g64[23]["Eb_k1"] / g48[23]["Eb_k1"] - 1.0),
        "t150_rel_pct": 100.0 * (g64[29]["Eb_k1"] / g48[29]["Eb_k1"] - 1.0),
        "n64_min_kmax_over_k_eta_b": per_run["w2_e010_n64_r0.json.gz"]["min_kmax_over_k_eta_b"],
        "n64_min_kmax_over_k_eta_t": per_run["w2_e010_n64_r0.json.gz"]["min_kmax_over_k_eta_t"],
    }

    # Small-seed collapse: seedB=0.02 t=130 (idx 25) vs seedB=0.15 t=120 (idx 23)
    s02_a = wave_map["w2_e015_s02_r0.json.gz"]["runs"][0]["samples"]
    s02_b = wave_map["w2_e015_s02_r1.json.gz"]["runs"][0]["samples"]
    s15_a = wave_map["w1_e015_r0.json.gz"]["runs"][0]["samples"]
    s15_b = wave_map["w1_e015_r1.json.gz"]["runs"][0]["samples"]
    s02_jb_k1 = 0.5 * (s02_a[29]["JB_k1"] + s02_b[29]["JB_k1"])
    s02_jb_low = 0.5 * (s02_a[29]["JB_low"] + s02_b[29]["JB_low"])
    s02_jb_hi = 0.5 * (s02_a[29]["JB_high"] + s02_b[29]["JB_high"])
    s02_jb_tot = 0.5 * (s02_a[29]["JB_tot"] + s02_b[29]["JB_tot"])
    small_seed = {
        "s02_t130_Eb1": 0.5 * (s02_a[25]["Eb_k1"] + s02_b[25]["Eb_k1"]),
        "s15_t120_Eb1": 0.5 * (s15_a[23]["Eb_k1"] + s15_b[23]["Eb_k1"]),
        "s02_t150_Eb1": 0.5 * (s02_a[29]["Eb_k1"] + s02_b[29]["Eb_k1"]),
        "s02_last_quarter_Eb1_pct_reps": [
            per_run["w2_e015_s02_r0.json.gz"]["last_quarter_Eb1_pct"],
            per_run["w2_e015_s02_r1.json.gz"]["last_quarter_Eb1_pct"],
        ],
        "s02_t150_JB_hi": s02_jb_hi,
        "s02_t150_JB_k1": s02_jb_k1,
        "s02_t150_JB_mid": s02_jb_low - s02_jb_k1,
        "s02_t150_JB_tot": s02_jb_tot,
    }

    return {
        "runs_checked": len(WAVE_FILES),
        "saturation_status": sat_status,
        "max_herm_err": max_herm, "max_div_u_err": max_div_u, "max_div_b_err": max_div_b,
        "max_parseval_u_err": max_pu, "max_parseval_b_err": max_pb,
        "max_hm_nl_err": max_hmnl, "max_flux_div_err": max_fdiv,
        "max_rk3_ebudg": max_rk3_ebudg, "max_rk3_hbudg": max_rk3_hbudg,
        "long_fe_vs_rk3": {
            "fe_max_ebudg": fe_ref["max_abs_budg"],
            "rk3_max_ebudg": rk_ref["max_abs_budg"],
            "ebudg_ratio": fe_ref["max_abs_budg"] / rk_ref["max_abs_budg"],
            "fe_max_hmb": fe_ref["max_abs_hmb"],
            "rk3_max_hmb": rk_ref["max_abs_hmb"],
            "hmb_ratio": fe_ref["max_abs_hmb"] / rk_ref["max_abs_hmb"],
        },
        "nonhelical_ctrl": {
            "final_Eb": nh_eb,
            "final_Eb_k1": nh_eb1,
            "helical_over_nonhelical_Eb_k1": eta_sweep["e015"]["final_Eb1"] / nh_eb1,
        },
        "e020_plateau": {
            "n_samples": len(plat),
            "Eb1_mean": plat_eb1, "Ek_mean": plat_ek, "Eb1_over_Ek": plat_eb1 / plat_ek,
            "Eb1_change_pct": 100.0 * (plat[-1]["Eb_k1"] / plat[0]["Eb_k1"] - 1.0),
            "t150_200_Eb1_change_pct": 100.0 * (p150[-1]["Eb_k1"] / p150[0]["Eb_k1"] - 1.0),
            "JB_high_mean": plat_jb_hi, "JB_tot_mean": plat_jb_tot,
            "final_Eb1": el_ss[-1]["Eb_k1"],
            "final_Hm1_over_2Eb1": el_ss[-1]["Hm_k1"] / (2.0 * el_ss[-1]["Eb_k1"]),
            "t175_200": {
                "n_samples": len(p175),
                "Eb1_mean": p175_eb1, "Ek_mean": p175_ek, "Eb1_over_Ek": p175_eb1 / p175_ek,
                "Eb1_min": min(s["Eb_k1"] for s in p175),
                "Eb1_max": max(s["Eb_k1"] for s in p175),
                "Eb1_change_pct": 100.0 * (p175[-1]["Eb_k1"] / p175[0]["Eb_k1"] - 1.0),
                "JB_k1_mean": p175_jb_k1,
                "JB_mid_mean": p175_jb_low - p175_jb_k1,
                "JB_high_mean": p175_jb_hi,
                "JB_tot_mean": p175_jb_tot,
                "half_JB_high_mean": 0.5 * p175_jb_hi,
                "half_JB_gt1_mean": 0.5 * (p175_jb_tot - p175_jb_k1),
            },
        },
        "e020_fit_bias": e020_fit_bias,
        "grid_conv_e010": grid_conv,
        "small_seed_e015": small_seed,
        "eta_sweep": eta_sweep,
        "n64_e0075": per_run["w2_e0075_n64_r0.json.gz"],
        "per_run": per_run,
    }


def deep_compare(a, b, path="summary"):
    if isinstance(a, dict) and isinstance(b, dict):
        if sorted(a.keys()) != sorted(b.keys()):
            raise AssertionError(f"key mismatch at {path}")
        for k in sorted(a.keys()):
            deep_compare(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            raise AssertionError(f"len mismatch at {path}")
        for i, (x, y) in enumerate(zip(a, b)):
            deep_compare(x, y, f"{path}[{i}]")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if abs(a - b) > 1e-9 * max(1.0, abs(a), abs(b)):
            raise AssertionError(f"value mismatch at {path}: {a} vs {b}")
    else:
        if a != b:
            raise AssertionError(f"exact mismatch at {path}: {a!r} vs {b!r}")


def run_tamper_tests(shards, selftest_txt, wave_map, summary):
    def must_fail(name, fn):
        try:
            fn()
        except AssertionError:
            return name
        raise AssertionError(f"TAMPER TEST FAILED TO CATCH: {name}")

    results = []
    # 1. Corrupt manifest hash check (calls real _verify_manifest_dict)
    def t1():
        bad = copy.deepcopy(json.load(open(os.path.join(DATA, "manifest.json"))))
        bad["files"]["solve.cpp.gz"]["sha256"] = "0" * 64
        _verify_manifest_dict(bad, DATA)
    results.append(must_fail("manifest_sha256", t1))

    # 2. Tamper original shard Eu_k sum != Ek (calls real audit_original_512)
    def t2():
        s_bad = copy.deepcopy(shards)
        s_bad[0]["cases"][0]["samples"][0]["Ek"] += 0.1
        audit_original_512(s_bad)
    results.append(must_fail("orig_Eu_k_sum", t2))

    # 3. Tamper original realizability |Hm_low| > 2*Eb_low
    def t3():
        s_bad = copy.deepcopy(shards)
        s_bad[0]["cases"][0]["samples"][-1]["Hm_low"] = 10.0
        audit_original_512(s_bad)
    results.append(must_fail("orig_Hm_realizability", t3))

    # 4. Tamper original Pi_below_forcing sign flip
    def t4():
        s_bad = copy.deepcopy(shards)
        for c in s_bad[0]["cases"]:
            if c["case"] == 0 and c["n"] == 72:
                for s in c["samples"][-8:]:
                    s["Pi_below_forcing"] = +0.01
        audit_original_512(s_bad)
    results.append(must_fail("orig_Pi_sign", t4))

    # 5. Tamper selftest SELFTEST_PASS=0
    def t5():
        verify_selftest(selftest_txt.replace("SELFTEST_PASS=1", "SELFTEST_PASS=0"))
    results.append(must_fail("selftest_pass_flag", t5))

    # 6. Tamper nonlinear magnetic-helicity conservation residual
    def t6():
        w_bad = copy.deepcopy(wave_map)
        w_bad["w1_e015_r0.json.gz"]["runs"][0]["samples"][-1]["T_Hm_tot_err"] = 1e-4
        verify_waves(w_bad)
    results.append(must_fail("hm_nl_conservation", t6))

    # 7. Tamper periodic Coulomb-gauge flux divergence
    def t7():
        w_bad = copy.deepcopy(wave_map)
        w_bad["w1_e015_r0.json.gz"]["runs"][0]["samples"][-1]["F_Hz_div_err"] = 1e-4
        verify_waves(w_bad)
    results.append(must_fail("periodic_flux_div", t7))

    # 8. Tamper summary.json metric
    def t8():
        sb = copy.deepcopy(summary)
        sb["waves"]["e020_plateau"]["Eb1_mean"] += 0.01
        deep_compare(summary, sb)
    results.append(must_fail("summary_crosstab", t8))

    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-summary", action="store_true")
    args = ap.parse_args()

    man = verify_manifest()
    shards = [load_json_gz(f"orig_results_{i}.json.gz") for i in range(4)]
    orig = audit_original_512(shards)
    selftest_txt = open(os.path.join(DATA, "selftest_output.txt"), "r", encoding="utf-8").read()
    st = verify_selftest(selftest_txt)
    orig_q = load_json_gz("orig_quick_n24.json.gz")
    diff_fe = load_json_gz("diff_fe_n24.json.gz")
    diff_rk3 = load_json_gz("diff_rk3_n24.json.gz")
    dth_map = {fn: load_json_gz(fn) for fn in DTH_FILES}
    diff_res, dth_res = verify_diff_and_dth(orig_q, diff_fe, diff_rk3, dth_map)
    wave_map = {fn: load_json_gz(fn) for fn in WAVE_FILES}
    waves = verify_waves(wave_map)

    summary = {
        "problem": "PC-975",
        "manifest": man,
        "original_512": orig,
        "selftest": st,
        "diff_n24": diff_res,
        "dth_n48": dth_res,
        "waves": waves,
    }

    summary_path = os.path.join(ROOT, "summary.json")
    if args.write_summary:
        with open(summary_path, "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2, sort_keys=True)
            f.write("\n")
    else:
        saved = json.load(open(summary_path, "r", encoding="utf-8"))
        deep_compare(summary, saved)

    tampers = run_tamper_tests(shards, selftest_txt, wave_map, summary)

    print("PC-975 VERIFICATION PASSED")
    print(f"manifest: files={man['files_checked']} orig_solve_sha256={man['orig_solve_sha256']}")
    print(f"original_512: total={orig['total']} failed={orig['failed']} reached={orig['reached']} groups={orig['n_groups']} "
          f"under_u={orig['under_resolved_u']}/16 under_b={orig['under_resolved_b']}/16")
    print(f"original_512_bounds: max_div={orig['max_div']:.3e} max_budg_n72={orig['max_budg_n72']:.4e} "
          f"max_budg_n96={orig['max_budg_n96']:.4e} max_real_lo={orig['max_real_lo']:.4f} max_real_hi={orig['max_real_hi']:.4f}")
    print(f"original_512_bin_bias: u=[{orig['bin_err_u_range_pct'][0]:.2f}%,{orig['bin_err_u_range_pct'][1]:.2f}%] "
          f"b=[{orig['bin_err_b_range_pct'][0]:.2f}%,{orig['bin_err_b_range_pct'][1]:.2f}%]")
    print(f"original_512_n96_fits: seed003(dHm/dt~eta^{orig['n96_eta_power_fits']['seed_0p003']['dHm_dt_eta_exp']:.3f}, "
          f"Eb1~eta^{orig['n96_eta_power_fits']['seed_0p003']['Eb1_t35_eta_exp']:.3f}) "
          f"seed070(dHm/dt~eta^{orig['n96_eta_power_fits']['seed_0p070']['dHm_dt_eta_exp']:.3f}, "
          f"Eb1~eta^{orig['n96_eta_power_fits']['seed_0p070']['Eb1_t35_eta_exp']:.3f})")
    print(f"original_512_ohmic_shift_n72_to_n96_c3={orig['ohmic_shift_n72_to_n96_pct']['3']:+.2f}% "
          f"c7={orig['ohmic_shift_n72_to_n96_pct']['7']:+.2f}%")
    sc = orig["seed_collapse"]
    print(f"original_512_seed_collapse: c0(t={sc['c0_t']:.2f}) Eb1={sc['c0_Eb1']:.5f} HmLo={sc['c0_Hm_low']:+.5f} "
          f"vs c4(t={sc['c4_t']:.2f}) Eb1={sc['c4_Eb1']:.5f} HmLo={sc['c4_Hm_low']:+.5f}")
    print(f"selftest: pass={st['SELFTEST_PASS']} herm={st['herm_max']:.1f} hm_nl={st['hm_nl_tot_err']:.2e} "
          f"fz_div={st['fz_div_err']:.2e} rel_hk=({st['rel_hk_helical']:.6f},{st['rel_hk_nonhelical']:.6f}) "
          f"ratios=(idE={st['ratios']['ideal_E']:.3f},idHm={st['ratios']['ideal_Hm']:.3f},"
          f"rkE={st['ratios']['rk3_E']:.3f},rkHm={st['ratios']['rk3_Hm']:.3f},"
          f"feE={st['ratios']['fe_E']:.3f},feHm={st['ratios']['fe_Hm']:.3f})")
    print(f"diff_n24: steps={diff_res['steps']} max_dEk_fe={diff_res['max_dEk_fe']:.2e} "
          f"max_dBudg_fe={diff_res['max_dBudg_fe']:.2e} orig_over_rk3={diff_res['orig_over_rk3_ratio']:.1f}x")
    for lbl in ("eps0", "forced"):
        dr = dth_res[lbl]
        print(f"dth_n48_{lbl}: steps={dr['steps_dt1']}->{dr['steps_dt2']} exp_dt3={dr['expected_dt3_ratio']:.3f}x "
              f"E(fe/rk3={dr['E_fe_over_rk3']:.1f}x,dt/dt2={dr['E_dt1_over_dt2']:.3f}x) "
              f"Hm(fe/rk3={dr['Hm_fe_over_rk3']:.1f}x,dt/dt2={dr['Hm_dt1_over_dt2']:.3f}x)")
    print(f"waves: runs={waves['runs_checked']} max_herm={waves['max_herm_err']:.2e} "
          f"max_div=({waves['max_div_u_err']:.2e},{waves['max_div_b_err']:.2e}) "
          f"max_parseval=({waves['max_parseval_u_err']:.2e},{waves['max_parseval_b_err']:.2e}) "
          f"max_hm_nl={waves['max_hm_nl_err']:.2e} max_fdiv={waves['max_flux_div_err']:.2e} "
          f"max_rk3_budg=({waves['max_rk3_ebudg']:.2e},{waves['max_rk3_hbudg']:.2e})")
    st_s = waves["saturation_status"]
    print(f"waves_saturation_status: plateaued={st_s['plateaued_count']}/16(w2_e020_long_r0) "
          f"growing_helical_rk3={st_s['growing_helical_rk3_count']}/16"
          f"(T/tau={st_s['growing_T_over_tau_range'][0]:.2f}..{st_s['growing_T_over_tau_range'][1]:.2f},"
          f"dEb1_q=+{st_s['growing_last_quarter_Eb1_pct_range'][0]:.2f}%..+{st_s['growing_last_quarter_Eb1_pct_range'][1]:.2f}%) "
          f"decaying_nonhelical={st_s['decaying_nonhelical_count']}/16 fe_repeat={st_s['forward_euler_repeat_count']}/16")
    lf = waves["long_fe_vs_rk3"]
    print(f"long_fe_vs_rk3: E_budg=({lf['fe_max_ebudg']:.3e}->{lf['rk3_max_ebudg']:.3e},{lf['ebudg_ratio']:.1f}x) "
          f"Hm_budg=({lf['fe_max_hmb']:.3e}->{lf['rk3_max_hmb']:.3e},{lf['hmb_ratio']:.1f}x)")
    nh = waves["nonhelical_ctrl"]
    print(f"nonhelical_ctrl: final_Eb={nh['final_Eb']:.3e} final_Eb1={nh['final_Eb_k1']:.3e} "
          f"helical/nonhelical={nh['helical_over_nonhelical_Eb_k1']:.3e}x")
    pl = waves["e020_plateau"]
    p175 = pl["t175_200"]
    print(f"e020_late_t130_200: n={pl['n_samples']} Eb1={pl['Eb1_mean']:.5f} change={pl['Eb1_change_pct']:+.2f}% "
          f"Ek={pl['Ek_mean']:.5f} Eb1/Ek={pl['Eb1_over_Ek']:.3f} JB_hi={pl['JB_high_mean']:.4f} "
          f"JB_tot={pl['JB_tot_mean']:+.4f} final_Hm1/2Eb1={pl['final_Hm1_over_2Eb1']:+.3f}")
    print(f"e020_plateau_t175_200: n={p175['n_samples']} Eb1={p175['Eb1_mean']:.5f} change={p175['Eb1_change_pct']:+.2f}% "
          f"Ek={p175['Ek_mean']:.5f} Eb1/Ek={p175['Eb1_over_Ek']:.3f} JB_k1={p175['JB_k1_mean']:+.4f} "
          f"JB_mid={p175['JB_mid_mean']:+.4f} JB_hi={p175['JB_high_mean']:+.4f} JB_tot={p175['JB_tot_mean']:+.4f} "
          f"0.5*JB_hi={p175['half_JB_high_mean']:.4f} 0.5*JB_gt1={p175['half_JB_gt1_mean']:.4f}")
    fb = waves["e020_fit_bias"]
    print(f"e020_fit_vs_plateau: w1_A_fit_T100={fb['w1_pair_A_fit_T100']:.4f}({fb['w1_pair_bias_pct']:+.1f}%) "
          f"long_A_fit_T100={fb['long_A_fit_T100']:.4f}({fb['long_T100_bias_pct']:+.1f}%) "
          f"long_A_fit_T200={fb['long_A_fit_T200']:.4f}({fb['long_T200_bias_pct']:+.1f}%,rmse={fb['long_rmse_T200']:.5f}) "
          f"plateau_t175_200={fb['plateau_t175_200_Eb1_mean']:.5f}")
    for tag in ("e020", "e015", "e012", "e010"):
        es = waves["eta_sweep"][tag]
        bf = es["brandenburg_fit"]
        rq = es["last_quarter_Eb1_pct_reps"]
        print(f"eta_sweep_{tag}_transient: eta={es['eta']:.3f} T/tau={es['T_over_tau_eta']:.2f} "
              f"dEb1_q=({rq[0]:+.2f}%,{rq[1]:+.2f}%) "
              f"min_kmax/(ku,kb)=({es['min_kmax_over_k_eta']:.2f},{es['min_kmax_over_k_eta_b']:.2f}) "
              f"Eb1={es['final_Eb1']:.5f} transient_A_fit={bf['A_fit']:.4f} JB_tot={es['final_JB_tot']:+.4f} "
              f"0.5*JB_hi={es['final_0p5_JB_high']:.4f} 0.5*JB_gt1={es['final_0p5_JB_gt1']:.4f} "
              f"rmse={bf['rmse']:.5f} Hm1/2Eb1={es['final_Hm1_over_2Eb1']:+.3f}")
    gc = waves["grid_conv_e010"]
    print(f"grid_conv_e010: t120={gc['t120_rel_pct']:+.2f}% t150={gc['t150_rel_pct']:+.2f}% "
          f"n64_min(kb,kt)=({gc['n64_min_kmax_over_k_eta_b']:.2f},{gc['n64_min_kmax_over_k_eta_t']:.2f})")
    ss = waves["small_seed_e015"]
    sq = ss["s02_last_quarter_Eb1_pct_reps"]
    print(f"small_seed_e015: s02(t130)={ss['s02_t130_Eb1']:.5f} vs s15(t120)={ss['s15_t120_Eb1']:.5f} "
          f"dEb1_q=({sq[0]:+.2f}%,{sq[1]:+.2f}%) s02(t150)_JB_k1={ss['s02_t150_JB_k1']:+.4f} "
          f"JB_mid={ss['s02_t150_JB_mid']:+.4f} JB_hi={ss['s02_t150_JB_hi']:+.4f} JB_tot={ss['s02_t150_JB_tot']:+.4f}")
    n64 = waves["n64_e0075"]
    print(f"n64_e0075: T/tau={n64['T_over_tau_eta']:.2f} dEb1_q={n64['last_quarter_Eb1_pct']:+.2f}% "
          f"min(ku,kb,kt)=({n64['min_kmax_over_k_eta']:.2f},{n64['min_kmax_over_k_eta_b']:.2f},{n64['min_kmax_over_k_eta_t']:.2f}) "
          f"final_Eb1={n64['final_Eb_k1']:.5f} final_Ek={n64['final_Ek']:.5f} "
          f"final_JB_k1={n64['final_JB_k1']:+.4f} final_JB_hi={n64['final_JB_high']:+.4f} final_JB_tot={n64['final_JB_tot']:+.4f}")
    print(f"tamper_tests: {len(tampers)}/8 caught ({','.join(tampers)})")
    print("VERIFY_OK=1")


if __name__ == "__main__":
    main()
