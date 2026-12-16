#!/usr/bin/env python3
"""Generate publication-grade vector/high-DPI figures for Breakthrough #2 (KM-Bounds v1.1)."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

B2 = Path(__file__).resolve().parent.parent
cohort = json.loads((B2 / "results" / "zero_error_cohort_audit.json").read_text())
pmc = json.loads((B2 / "results" / "pmc_cpsat_audit.json").read_text())
OUT = B2 / "paper" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Figure 1: (a) Exact Lean-verified Zero-Curve-Error Opposite-Winner curves + Z^2/p inset
#           (b) Zero-Curve-Error Delta-Z and Reporting Remedy Collapse across top 10 of 19 canonical cohorts
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.2), dpi=300, gridspec_kw={"width_ratios": [1.0, 1.18]})

t_arm0 = [0, 1, 1, 5, 5, 8]
s_arm0 = [1.0, 1.0, 99 / 100, 99 / 100, (99 / 100) * (4 / 44), (99 / 100) * (4 / 44)]
t_arm1 = [0, 3, 3, 7, 7, 8]
s_arm1 = [1.0, 1.0, 60 / 100, 60 / 100, (60 / 100) * (4 / 5), (60 / 100) * (4 / 5)]

ax1.step(t_arm0, s_arm0, where="post", color="#c0392b", lw=2.3, label="Arm 0 KM (A & B identical, 0.0000 diff)")
ax1.step(t_arm1, s_arm1, where="post", color="#2980b9", lw=2.3, linestyle="--", label="Arm 1 KM (A & B identical, 0.0000 diff)")
ax1.axvspan(1, 5, color="#c0392b", alpha=0.07, label="Arm 0 unobserved censor window (55 pts)")
ax1.axvspan(3, 7, color="#2980b9", alpha=0.07, label="Arm 1 unobserved censor window (55 pts)")
ax1.annotate(
    "Dataset A (c0=2, c1=6):\nU = +10.91, Z² = 9.35\np = 0.0022 (Arm 1 wins)",
    xy=(2.0, 0.85), xytext=(0.25, 0.27),
    fontsize=7.7, fontweight="bold", color="#1a5276",
    bbox=dict(boxstyle="round,pad=0.35", fc="#eaf2f8", ec="#2980b9", lw=0.8),
)
ax1.annotate(
    "Dataset B (c0=4, c1=4):\nU = -15.76, Z² = 26.96\np = 2.1e-7 (Arm 0 wins)",
    xy=(4.0, 0.55), xytext=(4.22, 0.72),
    fontsize=7.7, fontweight="bold", color="#78281f",
    bbox=dict(boxstyle="round,pad=0.35", fc="#fdedec", ec="#c0392b", lw=0.8),
)
ax1.set_xlim(0, 8.2)
ax1.set_ylim(0, 1.06)
ax1.set_xlabel("Follow-up Time (t)")
ax1.set_ylabel("Kaplan–Meier Survival S(t)")
ax1.set_title("(a) Lean-Verified Opposite Winners (0.0000 Curve Error)")
ax1.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.92)
ax1.grid(linestyle=":", alpha=0.4)

trials_sorted = sorted(cohort["trials"], key=lambda r: r["delta_Z"], reverse=True)[:10]
y = np.arange(len(trials_sorted))
h = 0.26
d5 = [r["remedy_delta_Z"]["ticks_5"] for r in trials_sorted]
d10 = [r["remedy_delta_Z"]["ticks_10"] for r in trials_sorted]
d20 = [r["remedy_delta_Z"]["ticks_20"] for r in trials_sorted]
lbls = [f"{r['display_name']} (N={r['n_total']})" for r in trials_sorted]

ax2.barh(y - h, d5, h, label="5-tick risk table (standard)", color="#c0392b", edgecolor="black", lw=0.4)
ax2.barh(y, d10, h, label="10-tick risk table", color="#e67e22", edgecolor="black", lw=0.4)
ax2.barh(y + h, d20, h, label="20-tick risk table", color="#2980b9", edgecolor="black", lw=0.4)
ax2.set_yticks(y)
ax2.set_yticklabels(lbls, fontsize=7.6)
ax2.invert_yaxis()
ax2.set_xlabel("Zero-Curve-Error Log-Rank Ambiguity ΔZ = |Z_max - Z_min|")
ax2.set_title("(b) Zero-Error ΔZ Across Cohorts & Tick Remedy")
ax2.legend(loc="lower right", fontsize=7.6, frameon=True)
ax2.grid(axis="x", linestyle=":", alpha=0.45)

fig.tight_layout()
fig.savefig(OUT / "fig1_theory_and_cohorts.png", dpi=300)
fig.savefig(OUT / "fig1_theory_and_cohorts.pdf")
plt.close(fig)

# Figure 2: Raw-Figure CP-SAT + Arb Attained Admissible p-Value Intervals Crossing alpha = 0.05
fig, ax = plt.subplots(figsize=(10.2, 3.85), dpi=300)
rows_plot = []
fl = [r for r in cohort["trials"] if r["trial_id"] == "survival_flchain"][0]
rows_plot.append((
    "Mayo Clinic FLC (N=7,874)\nExact 0.00 pp curve error",
    fl["true_p"], fl["p_min_arb"], fl["p_max_arb"], "#7c3aed",
))

label_map = {
    "PMC13839137_fig2b_sglt2i_af": ("Awashra et al. 2027 (PMC13839137)\nSGLT2i AF Ablation (raw tol 0.75 pp)", "0.75pp", "#dc2626"),
    "PMC13050068_fig5a_subtotal_vs_thym": ("Tajè et al. 2026 (PMC13050068)\nSubtotal vs Thymomectomy (raw tol 1.25 pp)", "1.25pp", "#ea580c"),
    "bonner_cran_ipdfromkm": ("Bonner NEJM 2006 (CRAN IPDfromKM)\nRT vs RT+Cetuximab (raw tol 1.50 pp)", "1.50pp", "#2563eb"),
}

for a in pmc["pmc_audits"]:
    cid = a["comp_id"]
    if cid in label_map:
        lbl, tol_k, col = label_map[cid]
        b = a["raw_envelope_bounds"][tol_k]
        rows_plot.append((lbl, a["published_logrank_p"], b["p_min_arb"], b["p_max_arb"], col))

y = np.arange(len(rows_plot))
ax.axvline(0.05, color="#111111", linestyle="--", lw=1.5, label="Significance threshold α = 0.05")
for i, (lbl, pub_p, p_lo, p_hi, col) in enumerate(rows_plot):
    ax.plot([p_lo, p_hi], [i, i], color=col, lw=5.2, solid_capstyle="round", alpha=0.88)
    ax.scatter([p_lo, p_hi], [i, i], color=col, s=38, zorder=4)
    ax.scatter([pub_p], [i], color="white", edgecolor="black", s=54, zorder=5, lw=1.2,
               label="Published / True-IPD p-value" if i == 0 else "")
    ax.text(max(p_hi, pub_p) + 0.012, i, f"[{p_lo:.4f}, {p_hi:.4f}]  (pub {pub_p:.4f})", va="center", fontsize=8.0, fontweight="bold")

ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows_plot], fontsize=8.2)
ax.invert_yaxis()
ax.set_xlabel("Attained Admissible Log-Rank p-Value Interval [p_min, p_max] (Verified Inner Bound, Arb)")
ax.set_title("Published Curves & Mayo FLC: Admissible Integer IPD Witnesses Crossing α = 0.05", pad=22)
ax.set_xlim(-0.01, 0.78)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=2, fontsize=8.4, frameon=False)
ax.grid(axis="x", linestyle=":", alpha=0.45)

fig.tight_layout()
fig.savefig(OUT / "fig2_pmc_flips.png", dpi=300)
fig.savefig(OUT / "fig2_pmc_flips.pdf")
plt.close(fig)
print("Generated v1.1 fig1_theory_and_cohorts.{png,pdf} and fig2_pmc_flips.{png,pdf}")
