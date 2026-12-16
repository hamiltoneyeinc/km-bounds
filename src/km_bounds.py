#!/usr/bin/env python3
"""
km_bounds.py — Exact Censoring Non-Identifiability Bounds for Reconstructed Kaplan-Meier Analyses

Implements:
  1. Exact rational Kaplan-Meier product-limit & Mantel-Haenszel log-rank oracle (fractions.Fraction)
     paired with rigorous Arb interval-arithmetic chi-squared(1) tail evaluation (ball radius < 1e-35).
  2. Efron (R survival::coxph default) and Breslow numerical Cox partial-likelihood HR MLEs.
  3. Zero-Curve-Error Audit of 19 canonical survival datasets (18 exact-IPD Rdatasets RCTs and
     observational cohorts + CRAN IPDfromKM Bonner NEJM 2006 digitized baseline; excluding paired-eye
     DRS `survival/diabetic` because unstratified log-rank tests assume independent subjects).
  4. Both 2-tick (N=100/arm) and Smooth 5-tick (N=500/arm, tau={0,2,4,6,8}) tie-free continuous-time
     opposite-significant-winner corollaries.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import flint
import numpy as np
from scipy.optimize import minimize_scalar

B2 = Path(__file__).resolve().parent.parent
DATA_DIR = B2 / "data"
RESULTS_DIR = B2 / "results"


def arb_chi2_sf_interval(z2: Fraction) -> tuple[float, float, str, float]:
    """Rigorous Arb enclosure [p_lo, p_hi] and radius of P(chi^2_1 >= z2) = erfc(sqrt(z2 / 2))."""
    flint.ctx.dps = 40
    if z2 <= 0:
        return 1.0, 1.0, "1.0", 0.0
    num = flint.arb(z2.numerator)
    den = flint.arb(z2.denominator)
    val = (num / (2 * den)).sqrt().erfc()
    lo = float(val.lower())
    hi = float(val.upper())
    rad = float(val.rad())
    mid_str = f"{float(val.mid()):.12g}"
    return lo, hi, mid_str, rad


def km_step_table(obs: list[tuple[Fraction, int]]) -> dict[Fraction, tuple[int, int, Fraction]]:
    ev_times = sorted({t for t, e in obs if e == 1})
    S = Fraction(1, 1)
    out = {}
    for t in ev_times:
        n = sum(1 for tt, _ in obs if tt >= t)
        d = sum(1 for tt, e in obs if tt == t and e == 1)
        S = S * Fraction(n - d, n)
        out[t] = (n, d, S)
    return out


def exact_km_diff(obs_a: list[tuple[Fraction, int]], obs_b: list[tuple[Fraction, int]]) -> Fraction:
    ta = km_step_table(obs_a)
    tb = km_step_table(obs_b)
    all_t = sorted(set(ta.keys()) | set(tb.keys()))
    sa = Fraction(1, 1)
    sb = Fraction(1, 1)
    max_d = Fraction(0, 1)
    for t in all_t:
        if t in ta:
            sa = ta[t][2]
        if t in tb:
            sb = tb[t][2]
        diff = abs(sa - sb)
        if diff > max_d:
            max_d = diff
    return max_d


def exact_mantel_haenszel(
    arm0: list[tuple[Fraction, int]],
    arm1: list[tuple[Fraction, int]],
) -> dict:
    ev_times = sorted({t for t, e in arm0 if e == 1} | {t for t, e in arm1 if e == 1})
    t0_sorted = sorted((t for t, _ in arm0), reverse=True)
    t1_sorted = sorted((t for t, _ in arm1), reverse=True)
    d0_map: dict[Fraction, int] = {}
    d1_map: dict[Fraction, int] = {}
    for t, e in arm0:
        if e == 1:
            d0_map[t] = d0_map.get(t, 0) + 1
    for t, e in arm1:
        if e == 1:
            d1_map[t] = d1_map.get(t, 0) + 1

    i0 = i1 = 0
    n0_len, n1_len = len(t0_sorted), len(t1_sorted)
    U = Fraction(0, 1)
    V = Fraction(0, 1)
    O0 = 0
    O1 = 0
    E0 = Fraction(0, 1)
    for t in reversed(ev_times):
        while i0 < n0_len and t0_sorted[i0] >= t:
            i0 += 1
        while i1 < n1_len and t1_sorted[i1] >= t:
            i1 += 1
        n0, n1 = i0, i1
        d0 = d0_map.get(t, 0)
        d1 = d1_map.get(t, 0)
        d = d0 + d1
        N = n0 + n1
        if N <= 0 or d <= 0:
            continue
        O0 += d0
        O1 += d1
        e0_t = Fraction(n0 * d, N)
        E0 += e0_t
        U += Fraction(d0) - e0_t
        if N > 1:
            V += Fraction(n0 * n1 * d * (N - d), N * N * (N - 1))

    Z2 = (U * U / V) if V > 0 else Fraction(0, 1)
    Z_signed = (1.0 if U >= 0 else -1.0) * math.sqrt(float(Z2))
    p_lo, p_hi, p_mid, p_rad = arb_chi2_sf_interval(Z2)
    return {
        "O0": O0,
        "O1": O1,
        "E0_float": float(E0),
        "U_num": U.numerator,
        "U_den": U.denominator,
        "U_float": float(U),
        "V_float": float(V),
        "Z2_float": float(Z2),
        "Z_signed": Z_signed,
        "p_arb_lo": p_lo,
        "p_arb_hi": p_hi,
        "p_arb_rad": p_rad,
        "p_mid": float(p_mid),
    }


def _extract_cox_rows(arm0: list[tuple[Fraction, int]], arm1: list[tuple[Fraction, int]]) -> list[tuple[int, int, int, int]]:
    ev_times = sorted({t for t, e in arm0 if e == 1} | {t for t, e in arm1 if e == 1})
    t0_sorted = sorted((t for t, _ in arm0), reverse=True)
    t1_sorted = sorted((t for t, _ in arm1), reverse=True)
    d0_map: dict[Fraction, int] = {}
    d1_map: dict[Fraction, int] = {}
    for t, e in arm0:
        if e == 1:
            d0_map[t] = d0_map.get(t, 0) + 1
    for t, e in arm1:
        if e == 1:
            d1_map[t] = d1_map.get(t, 0) + 1
    rows = []
    i0 = i1 = 0
    for t in reversed(ev_times):
        while i0 < len(t0_sorted) and t0_sorted[i0] >= t:
            i0 += 1
        while i1 < len(t1_sorted) and t1_sorted[i1] >= t:
            i1 += 1
        d0 = d0_map.get(t, 0)
        d1 = d1_map.get(t, 0)
        if d0 + d1 > 0 and i0 + i1 > 0:
            rows.append((i0, i1, d0, d1))
    return rows


def efron_cox_hr(arm0: list[tuple[Fraction, int]], arm1: list[tuple[Fraction, int]]) -> dict:
    """Efron partial log-likelihood numerical MLE (matching R survival::coxph default)."""
    rows = _extract_cox_rows(arm0, arm1)
    if not rows:
        return {"hr": 1.0, "ci95_lo": 1.0, "ci95_hi": 1.0, "beta": 0.0, "method": "efron"}

    def neg_loglik(beta: float) -> float:
        eb = math.exp(beta)
        ll = 0.0
        for n0, n1, d0, d1 in rows:
            d = d0 + d1
            ll += d1 * beta
            tot = n0 + n1 * eb
            ded = d0 + d1 * eb
            for ell in range(d):
                ll -= math.log(tot - (ell / d) * ded)
        return -ll

    res = minimize_scalar(neg_loglik, bounds=(-6.0, 6.0), method="bounded", options={"xatol": 1e-11})
    beta = float(res.x)
    eb = math.exp(beta)
    # Exact second derivative of Efron log-likelihood for Wald SE
    info = 0.0
    for n0, n1, d0, d1 in rows:
        d = d0 + d1
        tot = n0 + n1 * eb
        ded = d0 + d1 * eb
        for ell in range(d):
            frac = ell / d
            A = tot - frac * ded
            B = (n1 - frac * d1) * eb
            # d/dbeta log A = B / A; d^2/dbeta^2 log A = (B * A - B^2) / A^2 = (B/A)*(1 - B/A)
            p1 = B / A
            info += p1 * (1.0 - p1)
    se = 1.0 / math.sqrt(info) if info > 0 else float("nan")
    return {
        "method": "efron",
        "beta": beta,
        "hr": math.exp(beta),
        "ci95_lo": math.exp(beta - 1.95996398454 * se) if info > 0 else float("nan"),
        "ci95_hi": math.exp(beta + 1.95996398454 * se) if info > 0 else float("nan"),
    }


def breslow_cox_hr(arm0: list[tuple[Fraction, int]], arm1: list[tuple[Fraction, int]]) -> dict:
    """Breslow partial log-likelihood numerical MLE (for sensitivity cross-check)."""
    rows = _extract_cox_rows(arm0, arm1)
    if not rows:
        return {"hr": 1.0, "ci95_lo": 1.0, "ci95_hi": 1.0, "beta": 0.0, "method": "breslow"}

    def neg_loglik(beta: float) -> float:
        eb = math.exp(beta)
        ll = 0.0
        for n0, n1, d0, d1 in rows:
            ll += d1 * beta - (d0 + d1) * math.log(n0 + n1 * eb)
        return -ll

    res = minimize_scalar(neg_loglik, bounds=(-6.0, 6.0), method="bounded", options={"xatol": 1e-11})
    beta = float(res.x)
    eb = math.exp(beta)
    info = 0.0
    for n0, n1, d0, d1 in rows:
        p1 = (n1 * eb) / (n0 + n1 * eb)
        info += (d0 + d1) * p1 * (1.0 - p1)
    se = 1.0 / math.sqrt(info) if info > 0 else float("nan")
    return {
        "method": "breslow",
        "beta": beta,
        "hr": math.exp(beta),
        "ci95_lo": math.exp(beta - 1.95996398454 * se) if info > 0 else float("nan"),
        "ci95_hi": math.exp(beta + 1.95996398454 * se) if info > 0 else float("nan"),
    }


def shift_arm_censors_zero_error(
    obs: list[tuple[Fraction, int]],
    risk_grid: list[Fraction],
    mode: str,
) -> list[tuple[Fraction, int]]:
    ev_times = sorted({t for t, e in obs if e == 1})
    boundaries = sorted(set(ev_times) | set(risk_grid))
    max_t = max((t for t, _ in obs), default=Fraction(1))
    top = max_t + Fraction(1, 1)
    all_pts = sorted(set(boundaries) | {t for t, _ in obs} | {Fraction(0), top})
    min_gap = min(
        (all_pts[i + 1] - all_pts[i] for i in range(len(all_pts) - 1) if all_pts[i + 1] > all_pts[i]),
        default=Fraction(1),
    )
    eps = min_gap / Fraction(1000, 1)

    out = []
    for t, e in obs:
        if e == 1:
            out.append((t, 1))
            continue
        lo_candidates = [b for b in boundaries if b <= t]
        hi_candidates = [b for b in boundaries if b > t]
        b_lo = max(lo_candidates) if lo_candidates else Fraction(0, 1)
        b_hi = min(hi_candidates) if hi_candidates else top
        if mode == "early":
            new_t = b_lo
        elif mode == "late":
            new_t = b_hi - eps
            if new_t < b_lo:
                new_t = b_lo
        else:
            raise ValueError(mode)
        out.append((new_t, 0))
    return out


def verify_risk_table_equal(
    obs_a: list[tuple[Fraction, int]],
    obs_b: list[tuple[Fraction, int]],
    grid: list[Fraction],
) -> bool:
    for tau in grid:
        if sum(1 for t, _ in obs_a if t >= tau) != sum(1 for t, _ in obs_b if t >= tau):
            return False
    return True


def audit_zero_curve_error_trial(
    trial_id: str,
    display_name: str,
    design: str,
    comparison: str,
    arm0: list[tuple[Fraction, int]],
    arm1: list[tuple[Fraction, int]],
    n_ticks: int = 5,
) -> dict:
    max_t = max(max(t for t, _ in arm0), max(t for t, _ in arm1))
    grid = [Fraction(i, n_ticks) * max_t for i in range(n_ticks + 1)]

    true_mh = exact_mantel_haenszel(arm0, arm1)
    true_hr_ef = efron_cox_hr(arm0, arm1)
    true_hr_br = breslow_cox_hr(arm0, arm1)

    a0_early = shift_arm_censors_zero_error(arm0, grid, "early")
    a1_late = shift_arm_censors_zero_error(arm1, grid, "late")
    a0_late = shift_arm_censors_zero_error(arm0, grid, "late")
    a1_early = shift_arm_censors_zero_error(arm1, grid, "early")

    assert exact_km_diff(arm0, a0_early) == 0 and exact_km_diff(arm0, a0_late) == 0
    assert exact_km_diff(arm1, a1_early) == 0 and exact_km_diff(arm1, a1_late) == 0
    assert verify_risk_table_equal(arm0, a0_early, grid) and verify_risk_table_equal(arm0, a0_late, grid)
    assert verify_risk_table_equal(arm1, a1_early, grid) and verify_risk_table_equal(arm1, a1_late, grid)

    mh_hi = exact_mantel_haenszel(a0_early, a1_late)
    mh_lo = exact_mantel_haenszel(a0_late, a1_early)
    hr_hi_ef = efron_cox_hr(a0_early, a1_late)
    hr_lo_ef = efron_cox_hr(a0_late, a1_early)
    hr_hi_br = breslow_cox_hr(a0_early, a1_late)
    hr_lo_br = breslow_cox_hr(a0_late, a1_early)

    z_vals = [mh_lo["Z_signed"], true_mh["Z_signed"], mh_hi["Z_signed"]]
    z_min, z_max = min(z_vals), max(z_vals)
    if z_min <= 0.0 <= z_max:
        p_max_hi = 1.0
        p_min_lo = min(mh_lo["p_arb_lo"], mh_hi["p_arb_lo"])
    else:
        p_min_lo = min(mh_lo["p_arb_lo"], mh_hi["p_arb_lo"])
        p_max_hi = max(mh_lo["p_arb_hi"], mh_hi["p_arb_hi"])

    hr_ef_min = min(hr_lo_ef["hr"], hr_hi_ef["hr"], true_hr_ef["hr"])
    hr_ef_max = max(hr_lo_ef["hr"], hr_hi_ef["hr"], true_hr_ef["hr"])
    hr_br_min = min(hr_lo_br["hr"], hr_hi_br["hr"], true_hr_br["hr"])
    hr_br_max = max(hr_lo_br["hr"], hr_hi_br["hr"], true_hr_br["hr"])

    remedy = {}
    for nt in (5, 10, 20):
        g_r = [Fraction(i, nt) * max_t for i in range(nt + 1)]
        m1 = exact_mantel_haenszel(
            shift_arm_censors_zero_error(arm0, g_r, "early"),
            shift_arm_censors_zero_error(arm1, g_r, "late"),
        )
        m2 = exact_mantel_haenszel(
            shift_arm_censors_zero_error(arm0, g_r, "late"),
            shift_arm_censors_zero_error(arm1, g_r, "early"),
        )
        remedy[f"ticks_{nt}"] = round(abs(m1["Z_signed"] - m2["Z_signed"]), 5)

    return {
        "trial_id": trial_id,
        "display_name": display_name,
        "design": design,
        "comparison": comparison,
        "n_arm0": len(arm0),
        "n_arm1": len(arm1),
        "n_total": len(arm0) + len(arm1),
        "events_arm0": sum(e for _, e in arm0),
        "events_arm1": sum(e for _, e in arm1),
        "censors_total": sum(1 - e for _, e in arm0) + sum(1 - e for _, e in arm1),
        "censor_rate_pct": round(100.0 * (sum(1 - e for _, e in arm0) + sum(1 - e for _, e in arm1)) / (len(arm0) + len(arm1)), 1),
        "max_km_error_verified": 0.0,
        "true_Z": round(true_mh["Z_signed"], 5),
        "true_p": true_mh["p_mid"],
        "max_arb_rad": max(true_mh["p_arb_rad"], mh_lo["p_arb_rad"], mh_hi["p_arb_rad"]),
        "true_hr_efron": round(true_hr_ef["hr"], 4),
        "true_hr_breslow": round(true_hr_br["hr"], 4),
        "Z_min": round(z_min, 5),
        "Z_max": round(z_max, 5),
        "delta_Z": round(z_max - z_min, 5),
        "p_min_arb": p_min_lo,
        "p_max_arb": p_max_hi,
        "p_shift_ratio": round(p_max_hi / max(p_min_lo, 1e-300), 3) if p_min_lo > 1e-12 else None,
        "hr_min": round(hr_ef_min, 4),
        "hr_max": round(hr_ef_max, 4),
        "hr_breslow_range": [round(hr_br_min, 4), round(hr_br_max, 4)],
        "flips_0_05_zero_error": bool(p_min_lo < 0.05 < p_max_hi),
        "remedy_delta_Z": remedy,
    }


def to_frac(val: str) -> Fraction:
    return Fraction(str(val).strip())


def load_canonical_datasets() -> list[tuple[str, str, str, str, list, list]]:
    rd = DATA_DIR / "rdatasets"
    trials = []

    def read_csv_rows(fname: str) -> list[dict]:
        with open(rd / fname, newline="", encoding="utf-8") as f:
            return list(csv.DictReader(f))

    # 1. Bonner NEJM 2006 (CRAN IPDfromKM digitized baseline, NOT raw trial IPD!)
    rad_path = DATA_DIR / "radiationdata.json"
    if rad_path.exists():
        rad = json.loads(rad_path.read_text())
        def guyot_ipd(xs, ys, trisk, nrisk):
            pts = sorted(zip(xs, ys))
            scale = 100.0 if max(ys) > 1.5 else 1.0
            ts = [float(p[0]) for p in pts]
            ss = [min(1.0, max(0.0, float(p[1]) / scale)) for p in pts]
            for i in range(1, len(ss)):
                if ss[i] > ss[i - 1]:
                    ss[i] = ss[i - 1]
            n_int = len(nrisk)
            tr = [float(x) for x in trisk[:n_int]]
            nr = [int(round(x)) for x in nrisk[:n_int]]
            obs = []
            S_cur = 1.0
            n_cur = nr[0]
            for i in range(n_int - 1):
                t_lo, t_hi = tr[i], tr[i + 1]
                n_next = nr[i + 1]
                seg = [(t, s) for t, s in zip(ts, ss) if t_lo < t <= t_hi]
                if not seg:
                    c_tot = max(0, n_cur - n_next)
                    for k in range(c_tot):
                        obs.append((Fraction(str(round(t_lo + (k + 1) * (t_hi - t_lo) / (c_tot + 1), 4))), 0))
                    n_cur = n_next
                    continue
                S_end = seg[-1][1]
                c_hat = min(max(0, round(n_cur * (S_end / max(S_cur, 1e-9)) - n_next)), max(0, n_cur - n_next))
                n_at = n_cur
                s_hat = S_cur
                c_per = c_hat / max(len(seg), 1)
                c_acc = 0.0
                c_placed = 0
                for idx_s, (t_j, s_j) in enumerate(seg):
                    c_acc += c_per
                    c_now = min(int(round(c_acc)) - c_placed, max(0, c_hat - c_placed), max(0, n_at - n_next))
                    for _ in range(c_now):
                        obs.append((Fraction(str(round(t_j - 1e-3, 4))), 0))
                    n_at -= c_now
                    c_placed += c_now
                    d_j = max(0, min(n_at, round(n_at * (1.0 - s_j / s_hat)))) if (n_at > 0 and s_hat > 0) else 0
                    if d_j > n_at - n_next and idx_s == len(seg) - 1:
                        d_j = max(0, n_at - n_next)
                    for _ in range(d_j):
                        obs.append((Fraction(str(round(t_j, 4))), 1))
                    if d_j > 0 and n_at > 0:
                        s_hat *= (n_at - d_j) / n_at
                    n_at -= d_j
                while n_at > n_next:
                    obs.append((Fraction(str(round(t_hi - 1e-3, 4))), 0))
                    n_at -= 1
                S_cur = s_hat
                n_cur = n_next
            t_last = max(ts[-1], tr[-1])
            for _ in range(n_cur):
                obs.append((Fraction(str(round(t_last, 4))), 0))
            return obs
        a0 = guyot_ipd(rad["radio"]["V1"], rad["radio"]["V2"], rad["trisk"], rad["nrisk.radio"])
        a1 = guyot_ipd(rad["radioplus"]["V1"], rad["radioplus"]["V2"], rad["trisk"], rad["nrisk.radioplus"])
        trials.append(("bonner_nejm2006", "Bonner NEJM 2006 (IPDfromKM)", "Digitized Baseline", "RT vs RT+Cetuximab", a0, a1))

    # 2. Mayo Clinic flchain (Observational cohort)
    rows = read_csv_rows("survival__flchain.csv")
    a0 = [(to_frac(r["futime"]), int(r["death"])) for r in rows if r["sex"] == "F" and r["futime"] != "NA"]
    a1 = [(to_frac(r["futime"]), int(r["death"])) for r in rows if r["sex"] == "M" and r["futime"] != "NA"]
    trials.append(("survival_flchain", "Mayo Clinic FLC Cohort", "Obs. Cohort", "Female vs Male OS", a0, a1))

    # Note: survival/diabetic (DRS) is explicitly EXCLUDED because it uses a paired-eye design (197 patients, 2 eyes each)!

    # 3. Mayo PBC RCT
    rows = read_csv_rows("survival__pbc.csv")
    a0 = [(to_frac(r["time"]), 1 if r["status"] == "2" else 0) for r in rows if r["trt"] == "1"]
    a1 = [(to_frac(r["time"]), 1 if r["status"] == "2" else 0) for r in rows if r["trt"] == "2"]
    trials.append(("survival_pbc", "Mayo PBC Trial", "RCT", "D-penicillamine vs Placebo", a0, a1))

    # 4. Rotterdam Breast Cancer Cohort
    rows = read_csv_rows("survival__rotterdam.csv")
    a0 = [(to_frac(r["dtime"]), int(r["death"])) for r in rows if r["hormon"] == "0"]
    a1 = [(to_frac(r["dtime"]), int(r["death"])) for r in rows if r["hormon"] == "1"]
    trials.append(("survival_rotterdam", "Rotterdam Breast Cohort", "Obs. Cohort", "No Hormone vs Hormone", a0, a1))

    # 5. GBSG Breast Cancer RCT
    rows = read_csv_rows("survival__gbsg.csv")
    a0 = [(to_frac(r["rfstime"]), int(r["status"])) for r in rows if r["hormon"] == "0"]
    a1 = [(to_frac(r["rfstime"]), int(r["status"])) for r in rows if r["hormon"] == "1"]
    trials.append(("survival_gbsg", "GBSG Breast Trial", "RCT", "No Tamoxifen vs Tamoxifen", a0, a1))

    # 6. Colon Cancer Adjuvant RCT
    rows = read_csv_rows("survival__colon.csv")
    a0 = [(to_frac(r["time"]), int(r["status"])) for r in rows if r["etype"] == "2" and r["rx"] == "Obs"]
    a1 = [(to_frac(r["time"]), int(r["status"])) for r in rows if r["etype"] == "2" and r["rx"] == "Lev+5FU"]
    trials.append(("survival_colon", "NCCTG Colon Cancer Trial", "RCT", "Observation vs Lev+5FU", a0, a1))

    # 7. Ovarian Cancer RCT
    rows = read_csv_rows("survival__ovarian.csv")
    a0 = [(to_frac(r["futime"]), int(r["fustat"])) for r in rows if r["rx"] == "1"]
    a1 = [(to_frac(r["futime"]), int(r["fustat"])) for r in rows if r["rx"] == "2"]
    trials.append(("survival_ovarian", "Ovarian Cancer Trial", "RCT", "Regimen 1 vs Regimen 2", a0, a1))

    # 8. VA Lung Cancer RCT
    rows = read_csv_rows("survival__veteran.csv")
    a0 = [(to_frac(r["time"]), int(r["status"])) for r in rows if r["trt"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["status"])) for r in rows if r["trt"] == "2"]
    trials.append(("survival_veteran", "VA Lung Cancer Trial", "RCT", "Standard vs Test Chemo", a0, a1))

    # 9. HIV Drug Trial
    rows = read_csv_rows("KMsurv__drughiv.csv")
    a0 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["drug"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["drug"] == "2"]
    trials.append(("kmsurv_drughiv", "HIV Antiretroviral Trial", "RCT", "Drug 1 vs Drug 2", a0, a1))

    # 10. AML Maintenance RCT
    rows = read_csv_rows("survival__aml.csv")
    a0 = [(to_frac(r["time"]), int(r["cens"])) for r in rows if r["group"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["cens"])) for r in rows if r["group"] == "2"]
    trials.append(("survival_aml", "AML Maintenance Trial", "RCT", "Maintained vs Control", a0, a1))

    # 11. Mayo MGUS Cohort
    rows = read_csv_rows("survival__mgus2.csv")
    a0 = [(to_frac(r["futime"]), int(r["death"])) for r in rows if r["sex"] == "F"]
    a1 = [(to_frac(r["futime"]), int(r["death"])) for r in rows if r["sex"] == "M"]
    trials.append(("survival_mgus2", "Mayo MGUS2 Cohort", "Obs. Cohort", "Female vs Male OS", a0, a1))

    # 12. Kidney Catheter Cohort
    rows = read_csv_rows("KMsurv__kidney.csv")
    a0 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["type"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["type"] == "2"]
    trials.append(("kmsurv_kidney", "Kidney Catheter Cohort", "Obs. Cohort", "Surgical vs Percutaneous", a0, a1))

    # 13. Laryngeal Cancer Cohort
    rows = read_csv_rows("KMsurv__larynx.csv")
    a0 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["stage"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["stage"] == "2"]
    trials.append(("kmsurv_larynx", "Laryngeal Cancer Cohort", "Obs. Cohort", "Stage I vs Stage II", a0, a1))

    # 14. Bone Marrow Transplant Cohort
    rows = read_csv_rows("KMsurv__bmt.csv")
    a0 = [(to_frac(r["t2"]), int(r["d3"])) for r in rows if r["group"] == "1"]
    a1 = [(to_frac(r["t2"]), int(r["d3"])) for r in rows if r["group"] == "2"]
    trials.append(("kmsurv_bmt", "Bone Marrow Transplant Cohort", "Obs. Cohort", "ALL vs AML-Low DFS", a0, a1))

    # 15. Tongue Cancer Cohort
    rows = read_csv_rows("KMsurv__tongue.csv")
    a0 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["type"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["type"] == "2"]
    trials.append(("kmsurv_tongue", "Tongue Cancer Cohort", "Obs. Cohort", "Aneuploid vs Diploid", a0, a1))

    # 16. Lymphoma Transplant Cohort
    rows = read_csv_rows("KMsurv__hodg.csv")
    a0 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["gtype"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["gtype"] == "2"]
    trials.append(("kmsurv_hodg", "Lymphoma Graft Cohort", "Obs. Cohort", "Allogeneic vs Autologous", a0, a1))

    # 17. Allo/Auto Leukemia Cohort
    rows = read_csv_rows("KMsurv__alloauto.csv")
    a0 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["type"] == "1"]
    a1 = [(to_frac(r["time"]), int(r["delta"])) for r in rows if r["type"] == "2"]
    trials.append(("kmsurv_alloauto", "Allo/Auto BMT Cohort", "Obs. Cohort", "Allogeneic vs Autologous", a0, a1))

    # 18. Danish Melanoma Cohort
    rows = read_csv_rows("boot__melanoma.csv")
    a0 = [(to_frac(r["time"]), 1 if r["status"] == "1" else 0) for r in rows if r["ulcer"] == "0"]
    a1 = [(to_frac(r["time"]), 1 if r["status"] == "1" else 0) for r in rows if r["ulcer"] == "1"]
    trials.append(("boot_melanoma", "Danish Melanoma Cohort", "Obs. Cohort", "No Ulceration vs Ulceration", a0, a1))

    # 19. Gehan Leukemia RCT
    rows = read_csv_rows("MASS__gehan.csv")
    a0 = [(to_frac(r["time"]), int(r["cens"])) for r in rows if r["treat"] == "control"]
    a1 = [(to_frac(r["time"]), int(r["cens"])) for r in rows if r["treat"] == "6-MP"]
    trials.append(("mass_gehan", "Gehan Leukemia Trial", "RCT", "Control vs 6-MP", a0, a1))

    return trials


def verify_tiefree_opposite_winner_2tick() -> dict:
    ev0 = [(Fraction(1, 1), 1)] + [(Fraction(500 + k, 100), 1) for k in range(1, 41)]
    ev1 = [(Fraction(300 + k, 100), 1) for k in range(1, 41)] + [(Fraction(7, 1), 1)]
    surv = [(Fraction(8, 1), 0)] * 4
    arm0_A = ev0 + [(Fraction(2, 1), 0)] * 55 + surv
    arm1_A = ev1 + [(Fraction(6, 1), 0)] * 55 + surv
    arm0_B = ev0 + [(Fraction(4, 1), 0)] * 55 + surv
    arm1_B = ev1 + [(Fraction(4, 1), 0)] * 55 + surv
    assert exact_km_diff(arm0_A, arm0_B) == 0 and exact_km_diff(arm1_A, arm1_B) == 0
    grid = [Fraction(0), Fraction(8)]
    assert verify_risk_table_equal(arm0_A, arm0_B, grid) and verify_risk_table_equal(arm1_A, arm1_B, grid)
    all_ev_t = [t for t, e in arm0_A + arm1_A if e == 1]
    assert len(all_ev_t) == 82 and len(set(all_ev_t)) == 82
    mh_A = exact_mantel_haenszel(arm0_A, arm1_A)
    mh_B = exact_mantel_haenszel(arm0_B, arm1_B)
    hr_A = efron_cox_hr(arm0_A, arm1_A)
    hr_B = efron_cox_hr(arm0_B, arm1_B)
    return {
        "n_per_arm": 100,
        "risk_ticks": [0, 8],
        "risk_table": [100, 4],
        "distinct_event_times": 82,
        "tied_events": 0,
        "max_km_error": 0.0,
        "hr_ratio": round(hr_B["hr"] / hr_A["hr"], 2),
        "dataset_A": {**mh_A, "hr": round(hr_A["hr"], 4), "hr_ci95": [round(hr_A["ci95_lo"], 4), round(hr_A["ci95_hi"], 4)]},
        "dataset_B": {**mh_B, "hr": round(hr_B["hr"], 4), "hr_ci95": [round(hr_B["ci95_lo"], 4), round(hr_B["ci95_hi"], 4)]},
    }


def verify_tiefree_opposite_winner_5tick() -> dict:
    """Smooth 5-tick risk table (tau = {0, 2, 4, 6, 8}) tie-free opposite-significant-winner witness!"""
    N0, d0b, d1b, c0, c1 = 500, 30, 35, 90, 85
    rem0 = N0 - 4 * (1 + d0b + c0)  # 500 - 4*121 = 16
    rem1 = N0 - 4 * (1 + d1b + c1)  # 500 - 4*121 = 16
    a0A, a1A, a0B, a1B = [], [], [], []
    for k in range(4):
        b = 2000 * k
        ev0 = [(Fraction(b + 50, 1000), 1)] + [(Fraction(b + 1400 + 5 * j, 1000), 1) for j in range(d0b)]
        ev1 = [(Fraction(b + 600 + 5 * j, 1000), 1) for j in range(d1b)] + [(Fraction(b + 1900, 1000), 1)]
        a0A.extend(ev0 + [(Fraction(b + 300, 1000), 0)] * c0)
        a1A.extend(ev1 + [(Fraction(b + 1700, 1000), 0)] * c1)
        a0B.extend(ev0 + [(Fraction(b + 1100, 1000), 0)] * c0)
        a1B.extend(ev1 + [(Fraction(b + 1100, 1000), 0)] * c1)
    for lst in (a0A, a0B):
        lst.extend([(Fraction(8, 1), 0)] * rem0)
    for lst in (a1A, a1B):
        lst.extend([(Fraction(8, 1), 0)] * rem1)
    grid5 = [Fraction(2 * k, 1) for k in range(5)]
    assert exact_km_diff(a0A, a0B) == 0 and exact_km_diff(a1A, a1B) == 0
    assert verify_risk_table_equal(a0A, a0B, grid5) and verify_risk_table_equal(a1A, a1B, grid5)
    evs = [t for t, e in a0A + a1A if e == 1]
    assert len(evs) == len(set(evs))
    rt = [sum(1 for t, _ in a0A if t >= tau) for tau in grid5]
    mhA = exact_mantel_haenszel(a0A, a1A)
    mhB = exact_mantel_haenszel(a0B, a1B)
    hrA = efron_cox_hr(a0A, a1A)
    hrB = efron_cox_hr(a0B, a1B)
    return {
        "n_per_arm": N0,
        "risk_ticks": [0, 2, 4, 6, 8],
        "risk_table": rt,
        "distinct_event_times": len(evs),
        "tied_events": 0,
        "max_km_error": 0.0,
        "dataset_A": {**mhA, "hr": round(hrA["hr"], 4), "hr_ci95": [round(hrA["ci95_lo"], 4), round(hrA["ci95_hi"], 4)]},
        "dataset_B": {**mhB, "hr": round(hrB["hr"], 4), "hr_ci95": [round(hrB["ci95_lo"], 4), round(hrB["ci95_hi"], 4)]},
    }


def main() -> int:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    trials = load_canonical_datasets()
    trial_results = []
    for tid, dname, design, comp, a0, a1 in trials:
        res = audit_zero_curve_error_trial(tid, dname, design, comp, a0, a1, n_ticks=5)
        trial_results.append(res)
        flag = " *** ZERO-ERROR 0.05 FLIP ***" if res["flips_0_05_zero_error"] else ""
        print(
            f"  {dname:30s} [{design:18s}] N={res['n_total']:4d} | "
            f"p={res['true_p']:.5f} | p_range=[{res['p_min_arb']:.5f}, {res['p_max_arb']:.5f}] | "
            f"dZ={res['delta_Z']:.4f} | HR_efron=[{res['hr_min']:.3f}, {res['hr_max']:.3f}]{flag}"
        )

    tf2 = verify_tiefree_opposite_winner_2tick()
    tf5 = verify_tiefree_opposite_winner_5tick()
    print(
        f"\n5-TICK SMOOTH TIE-FREE COROLLARY (N={tf5['n_per_arm']}/arm, rt={tf5['risk_table']}, 0 ties):\n"
        f"  A: U={tf5['dataset_A']['U_float']:+.2f}, Z2={tf5['dataset_A']['Z2_float']:.3f}, p={tf5['dataset_A']['p_mid']:.5f}, HR={tf5['dataset_A']['hr']}\n"
        f"  B: U={tf5['dataset_B']['U_float']:+.2f}, Z2={tf5['dataset_B']['Z2_float']:.3f}, p={tf5['dataset_B']['p_mid']:.5f}, HR={tf5['dataset_B']['hr']}"
    )

    med_5 = float(np.median([r["remedy_delta_Z"]["ticks_5"] for r in trial_results]))
    med_10 = float(np.median([r["remedy_delta_Z"]["ticks_10"] for r in trial_results]))
    med_20 = float(np.median([r["remedy_delta_Z"]["ticks_20"] for r in trial_results]))
    out = {
        "schema_version": "1.1",
        "zero_curve_error_cohort_count": len(trial_results),
        "rct_count": sum(1 for r in trial_results if r["design"] == "RCT"),
        "obs_cohort_count": sum(1 for r in trial_results if r["design"] == "Obs. Cohort"),
        "digitized_baseline_count": sum(1 for r in trial_results if r["design"] == "Digitized Baseline"),
        "excluded_datasets": [
            {
                "dataset": "survival/diabetic (Diabetic Retinopathy Study)",
                "reason": "Paired-eye design (197 patients contributing 2 eyes each); unstratified two-arm log-rank and Cox tests assume independent subjects.",
            }
        ],
        "zero_curve_error_flips_0_05": [r["trial_id"] for r in trial_results if r["flips_0_05_zero_error"]],
        "median_delta_Z": round(med_5, 4),
        "median_delta_Z_ticks_10": round(med_10, 4),
        "median_delta_Z_ticks_20": round(med_20, 4),
        "median_reduction_5_to_10_pct": round(100.0 * (med_5 - med_10) / med_5, 1),
        "median_reduction_5_to_20_pct": round(100.0 * (med_5 - med_20) / med_5, 1),
        "max_delta_Z": round(float(max(r["delta_Z"] for r in trial_results)), 4),
        "max_arb_rad_all_trials": max(r["max_arb_rad"] for r in trial_results),
        "trials": trial_results,
        "tiefree_opposite_winner_corollary": tf2,
        "tiefree_opposite_winner_5tick": tf5,
    }
    raw = json.dumps(out, indent=2)
    out_path = RESULTS_DIR / "zero_error_cohort_audit.json"
    out_path.write_text(raw, encoding="utf-8")
    print(f"\nSaved {out_path} (median dZ: 5-tick={med_5:.4f} -> 10-tick={med_10:.4f} [-{out['median_reduction_5_to_10_pct']}%] -> 20-tick={med_20:.4f} [-{out['median_reduction_5_to_20_pct']}%])")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
