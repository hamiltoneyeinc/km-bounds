#let cohort = json("../results/zero_error_cohort_audit.json")
#let pmc = json("../results/pmc_cpsat_audit.json")
#let tf2 = cohort.tiefree_opposite_winner_corollary
#let tf5 = cohort.tiefree_opposite_winner_5tick
#let a138 = pmc.pmc_audits.at(0)
#let a130 = pmc.pmc_audits.at(1)
#let abon = pmc.pmc_audits.at(2)
#let b138 = a138.raw_envelope_bounds.at("0.75pp")
#let b130 = a130.raw_envelope_bounds.at("1.25pp")
#let bbon = abon.raw_envelope_bounds.at("1.50pp")

#set document(
  title: "Exact Censoring Non-Identifiability in Reconstructed Kaplan-Meier Survival Analyses: Formal Proofs in Lean 4 and Empirical Audit of Published Curves",
  author: "Christopher Hamilton, O.D.",
)
#set page(
  paper: "us-letter",
  margin: (x: 0.82in, y: 0.82in),
  numbering: "1",
  number-align: center,
)
#set text(font: "New Computer Modern", size: 9.8pt)
#set par(justify: true, leading: 0.56em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): it => {
  v(0.60em)
  text(size: 11.8pt, weight: "bold", it)
  v(0.20em)
}
#show heading.where(level: 2): it => {
  v(0.40em)
  text(size: 10.3pt, weight: "bold", it)
  v(0.14em)
}
#show raw.where(block: true): it => block(
  fill: luma(246),
  stroke: (left: 2pt + rgb("#1a5276")),
  inset: (x: 8pt, y: 5pt),
  radius: 2pt,
  width: 100%,
  text(size: 8.1pt, it),
)

#let fmt4(x) = str(calc.round(x, digits: 4))
#let fmt3(x) = str(calc.round(x, digits: 3))
#let fmt5(x) = str(calc.round(x, digits: 5))
#let fmt2(x) = str(calc.round(x, digits: 2))

#align(center)[
  #text(size: 14.8pt, weight: "bold")[
    Exact Censoring Non-Identifiability in Reconstructed Kaplan--Meier Survival Analyses: Formal Proofs in Lean 4 and Empirical Audit of Published Curves
  ]
  #v(0.48em)
  #text(size: 10.2pt)[
    *Christopher Hamilton, O.D.*#footnote[Independent clinical researcher; ORCID `0009-0007-5367-8615`. Reproducible Lean 4.33.1 proof suite (`KMBounds`), exact rational + Arb + OR-Tools CP-SAT `km-bounds` auditor, pinned dataset manifests, replayable integer witness tables, and independent clean-room verification receipts accompany this manuscript. Contact: `christopherhamiltonresearch@gmail.com`.]
  ]
  #v(0.18em)
  #text(size: 8.8pt, fill: luma(85))[Preprint (Not Yet Peer Reviewed) --- December 2026]
]

#v(0.42em)
#block(
  fill: luma(248),
  stroke: 0.6pt + luma(180),
  inset: 9.5pt,
  radius: 3pt,
)[
  #text(weight: "bold")[Abstract.]
  Secondary survival meta-analyses routinely reconstruct individual patient data (IPD) from published Kaplan--Meier (KM) curves and risk tables using heuristic algorithms such as Guyot et al. (2012) and `IPDfromKM` (Liu et al., 2021), reporting single-point log-rank $p$-values and Cox hazard ratios (HRs) as though survival histories were uniquely identified. We establish mathematically and verify empirically that two-arm survival tests are *structurally non-identifiable* from arm-wise KM curves, risk tables, and event totals---*even under zero digitization error (`0.0000` curve discrepancy)*. First, in a `sorry`-free, `leanchecker`-verified Lean 4.33.1 library (`KMBounds`, 11 theorems, strictly standard axioms), we prove exact product-limit invariance under intra-interval censoring shifts, a global monotonic sandwich theorem for the Mantel--Haenszel numerator $U = sum (O_0 - E_0)$, and an opposite-significant-winner theorem: two datasets (`N = 100`/arm) sharing identical arm-wise KM curves at all $t in QQ$, identical risk tables, and identical event totals achieve opposite significant verdicts ($U_A = +10.91, Z_A^2 > 9, p = 0.0022$ favoring Arm 1 vs. $U_B = -15.76, Z_B^2 > 26, p = 2.07 times 10^(-7)$ favoring Arm 0). Two 100% tie-free continuous-time corollaries rule out tied-event or two-tick artifacts: a 2-tick corollary (`N = 100`/arm, 82 distinct events) gives a `4.84x` Efron HR reversal ($"HR"_A = #tf2.dataset_A.hr, p = #fmt5(tf2.dataset_A.p_mid)$ vs. $"HR"_B = #tf2.dataset_B.hr, p = #fmt5(tf2.dataset_B.p_mid)$), and a *smooth 5-tick risk-table corollary* (`N = 500`/arm, risk table `500 -> 379 -> 258 -> 137 -> 16`, 268 distinct events, `0` ties, `0.0000` error) still yields opposite significant winners ($p = #fmt4(tf5.dataset_A.p_mid), "HR"_A = #tf5.dataset_A.hr$ vs. $p = #fmt4(tf5.dataset_B.p_mid), "HR"_B = #tf5.dataset_B.hr$). Second, across *#cohort.zero_curve_error_cohort_count* canonical independent-subject survival cohorts (#cohort.rct_count RCTs, #cohort.obs_cohort_count observational cohorts, #cohort.digitized_baseline_count digitized baseline) under exact `0.0000` curve error, median 5-tick log-rank ambiguity is $Delta Z = #cohort.median_delta_Z$ (up to $#cohort.max_delta_Z$ in `KMsurv/kidney`), with Mayo Clinic `flchain` (`N = 7,874`, true $p = 0.05072$) crossing $alpha = 0.05$ (`[0.04273, 0.05597]`) at *zero pixel error*. Third, applying our OR-Tools CP-SAT + rigorous `Arb` interval-arithmetic auditor (`km-bounds`, ball radius $< 10^(-40)$) directly against raw digitized curves across two published 2026--2027 PMC `IPDfromKM` meta-analyses and the canonical CRAN `IPDfromKM` Bonner *NEJM* 2006 coordinates yields attained admissible ranges (verified inner bounds) that contain the published $p$-value and cross $alpha = 0.05$ in all three cases: `PMC13839137` (`0.75 pp` raw tolerance: $p in [#fmt4(b138.p_min_arb), #fmt4(b138.p_max_arb)]$, Efron HR #fmt3(b138.hr_efron_at_min_p) vs. #fmt3(b138.hr_efron_at_max_p)), `PMC13050068` Subtotal vs. Thymomectomy (`1.25 pp` raw tolerance: $p in [#fmt4(b130.p_min_arb), #fmt4(b130.p_max_arb)]$), and Bonner *NEJM* 2006 (`1.50 pp` raw tolerance: $p in [#fmt4(bbon.p_min_arb), #fmt4(bbon.p_max_arb)]$). We quantify reporting remedies and release `km-bounds` so reviewers can verify admissible $[p_min, p_max]$ and $["HR"_min, "HR"_max]$ ranges alongside any secondary curve reconstruction.
]

= Introduction

Secondary meta-analyses frequently pool time-to-event outcomes from published trials that do not share raw individual patient data (IPD). Building on Guyot et al. (2012) and widely used software including `ipdfc` (Wei & Royston, 2017) and `IPDfromKM` (Liu et al., 2021), analysts digitize published Kaplan--Meier (KM) curves, transcribe printed "number at risk" tables, reconstruct a single deterministic synthetic patient dataset (typically assuming uniform censoring inside each risk-table interval), and compute pooled log-rank tests and Cox hazard ratios. Prior methodological evaluations (e.g., Saluja et al., 2019; Liu et al., 2021) documented high average fidelity when point reconstructions are benchmarked against known IPD, while noting that censoring assumptions can perturb secondary estimates.

Standard workflow checks verify only whether a single reconstructed dataset closely tracks the published curve (e.g., RMSE $< 0.01$ or max deviation $< 1.5$ percentage points) and risk table. That validation rests on a tacit identifiability premise: *if two synthetic patient tables reproduce the same arm-wise KM curves and risk tables, their two-arm comparison statistics should closely agree.*

We prove that this premise is *mathematically false*. Even when published curves are digitized with *literally zero error (`0.0000` discrepancy at every $t$)*, every risk-table entry matches identically, and event totals are known exactly, the timing of censored subjects *between consecutive own-arm events inside each risk-table interval* is unobservable from arm-wise curves---yet directly alters the opposing arm's at-risk denominator $n_a(t')$ at every event time $t'$ of the other arm.

*Scope Clarification.* Our results do *not* claim that the original primary clinical trials (whose investigators held true patient-level IPD) were misanalyzed. Rather, our theorems and `km-bounds` auditor govern *secondary survival inference reconstructed solely from published aggregate KM curves and risk tables*.

= Exact Mathematical Theory & Machine Verification in Lean 4

Let arm $a in {0, 1}$ consist of $N_a$ subjects with follow-up times and event indicators $(t_(a,i), delta_(a,i))$. Define $n_a(t) = |{i : t_(a,i) gt.eq t}|$ and $d_a(t) = |{i : t_(a,i) = t and delta_(a,i) = 1}|$. The exact arm-wise Kaplan--Meier product-limit estimator is
$ S_a(t) = product_(e lt.eq t) (1 - d_a(e) / n_a(e)). $
Across pooled distinct event times $t in cal(E)_0 union cal(E)_1$, the exact Mantel--Haenszel log-rank numerator, hypergeometric variance, and chi-square statistic are
$ U = sum_t (d_0(t) - (n_0(t) d(t)) / (n_0(t) + n_1(t))), quad V = sum_t (n_0(t) n_1(t) d(t) (N(t) - d(t))) / (N(t)^2 (N(t) - 1)), quad Z^2 = U^2 / V, $
where $d(t) = d_0(t) + d_1(t)$ and $N(t) = n_0(t) + n_1(t)$. Throughout this manuscript, Cox hazard ratios are computed via exact Efron partial-likelihood numerical MLE (matching R `survival::coxph` default; Breslow sensitivity values are co-logged in the JSON receipts), and two-sided $chi^2_1$ tail $p$-values are evaluated via rigorous midpoint-radius interval arithmetic (`python-flint` `Arb`, maximum ball radius $< 10^(-40)$ across all reported cohorts and witnesses).

== Three Machine-Verified Theorems in `KMBounds.NonIdentifiability`

We formalize and verify three core structural results in Lean 4.33.1 (`KMBounds/NonIdentifiability.lean`, 11 theorems, zero `sorry`, strictly standard axioms `{propext, Classical.choice, Quot.sound}`, replayed by standalone `leanchecker` with exit code `0`):

1. *Product-Limit Invariance (`km_invariance_of_same_event_risks`, `atRisk_shift_censor_invariant`):* Partition time by $cal(B)_a = cal(E)_a union {tau_m}$, the union of arm $a$'s own event times and risk-table checkpoints. Moving any censored observation $c in [b_"lo", b_"hi")$ to any $c' in [b_"lo", b_"hi")$ preserves $n_a(e)$ at every own-arm event $e in cal(E)_a$ and preserves $R_a(tau_m)$ at every checkpoint $tau_m$, hence preserves $S_a(t)$ *identically at every $t in QQ$* (`0.0000` error).
2. *Cross-Arm Monotonicity & Global Sandwich (`mh_expected_mono_n0`, `mh_expected_antimono_n1`, `mh_deviation_global_sandwich`):* At any event time $t$, $E_0(t) = n_0(t) d(t) / (n_0(t) + n_1(t))$ is strictly increasing in $n_0(t)$ and strictly decreasing in $n_1(t)$. Over *all* exponentially many censoring placements preserving fixed arm-wise curves and risk tables, the global signed numerator $U = sum (O_0 - E_0)$ is strictly sandwiched between two extremal placements:
   - *Upper bound ($U_max$):* shift all Arm-0 censorings as early as admissible ($n_0^"lo"$) and all Arm-1 censorings as late as admissible ($n_1^"hi"$).
   - *Lower bound ($U_min$):* shift all Arm-0 censorings as late as admissible ($n_0^"hi"$) and all Arm-1 censorings as early as admissible ($n_1^"lo"$).
3. *Zero-Curve-Error Opposite-Significant-Winner Theorem (`same_curves_opposite_significant_winners`):* Two concrete datasets (`N = 100`/arm, `41` events/arm, `55` censorings/arm, risk table `100 -> 4` at $tau in {0, 8}$) have identical KM step functions $S_0(t), S_1(t)$ at every $t in QQ$ and identical risk tables, yet placing censorings at $(c_0, c_1) = (2, 6)$ (Dataset A) vs. $(4, 4)$ (Dataset B) reverses both the sign and significance of the trial:
   - *Dataset A:* $U_A = +10.910 > 0$, $Z_A^2 = 9.346 > 9$ ($p = 0.0022$, *Arm 1 significantly superior*).
   - *Dataset B:* $U_B = -15.762 < 0$, $Z_B^2 = 26.964 > 26$ ($p = 2.07 times 10^(-7)$, *Arm 0 significantly superior*).

== Two Tie-Free Continuous-Time Corollaries (2-Tick and Smooth 5-Tick)

To rule out artifacts from tied event times *or* from a sparse two-tick risk table, we verify two strictly tie-free continuous-time witnesses under exact `0.0000` KM curve error:

- *2-Tick Tie-Free Corollary (N = #tf2.n_per_arm/arm, #tf2.distinct_event_times distinct event times, 0 ties):* Dataset A yields $Z_A^2 = #fmt4(tf2.dataset_A.Z2_float)$, $p = #fmt5(tf2.dataset_A.p_mid)$, Efron $"HR"_A = #tf2.dataset_A.hr$ (95% CI [#tf2.dataset_A.hr_ci95.at(0), #tf2.dataset_A.hr_ci95.at(1)]); Dataset B yields $Z_B^2 = #fmt4(tf2.dataset_B.Z2_float)$, $p = #fmt5(tf2.dataset_B.p_mid)$, Efron $"HR"_B = #tf2.dataset_B.hr$ (95% CI [#tf2.dataset_B.hr_ci95.at(0), #tf2.dataset_B.hr_ci95.at(1)])---a #tf2.hr_ratio#text[x] hazard-ratio reversal across `HR = 1.0` with $p < 0.001$ in opposite directions.
- *Smooth 5-Tick Tie-Free Corollary (N = #tf5.n_per_arm/arm, risk ticks {0, 2, 4, 6, 8}, smooth risk table 500 -> 379 -> 258 -> 137 -> 16, #tf5.distinct_event_times distinct event times, 0 ties, 0.0000 curve error):* Even with a realistic multi-interval clinical risk table and zero event ties, shifting unobserved censorings strictly inside each `[tau_m, tau_(m+1))` interval reverses both log-rank significance and Cox 95% CIs:
  - *Dataset A:* $U_A = +#fmt2(tf5.dataset_A.U_float)$, $Z_A^2 = #fmt3(tf5.dataset_A.Z2_float)$, $p = #fmt4(tf5.dataset_A.p_mid)$, Efron $"HR"_A = #tf5.dataset_A.hr$ (95% CI [#tf5.dataset_A.hr_ci95.at(0), #tf5.dataset_A.hr_ci95.at(1)], *Arm 1 wins*).
  - *Dataset B:* $U_B = #fmt2(tf5.dataset_B.U_float)$, $Z_B^2 = #fmt3(tf5.dataset_B.Z2_float)$, $p = #fmt4(tf5.dataset_B.p_mid)$, Efron $"HR"_B = #tf5.dataset_B.hr$ (95% CI [#tf5.dataset_B.hr_ci95.at(0), #tf5.dataset_B.hr_ci95.at(1)], *Arm 0 wins*).

= Regime I: Zero-Curve-Error Audit of 19 Canonical Survival Cohorts

To measure structural censoring non-identifiability on real survival data, we audited *#cohort.zero_curve_error_cohort_count* canonical independent-subject survival datasets (#cohort.rct_count randomized trials, #cohort.obs_cohort_count observational cohorts, and #cohort.digitized_baseline_count canonical digitized baseline from CRAN `IPDfromKM` `Radiationdata`, Bonner *NEJM* 2006, `N = 424`), pinned by SHA-256 hash. One paired-eye dataset (`survival/diabetic`, Diabetic Retinopathy Study, 197 patients contributing 2 eyes each) was explicitly excluded because unstratified two-arm log-rank and Cox models assume independent subjects. Using a standard 5-tick risk table, we compute exact rational $U, V, Z^2$, rigorous `Arb` $chi^2_1$ intervals $[p_min, p_max]$ (max radius `< 10^(-40)`), and Efron Cox HR ranges while asserting `max |S_a(t) - S_a^true(t)| == 0` identically on every arm.

#figure(
  image("figures/fig1_theory_and_cohorts.png", width: 99%),
  caption: [(a) Exact arm-wise KM curves of our Lean 4.33.1 `N = 100`/arm opposite-winner theorem: Datasets A and B share strictly identical step curves (`0.0000` error) yet flip from $p = 0.0022$ favoring Arm 1 to $p = 2.1 times 10^(-7)$ favoring Arm 0. (b) Zero-curve-error log-rank ambiguity $Delta Z$ across the top 10 of 19 canonical independent-subject survival cohorts under 5-tick, 10-tick, and 20-tick risk tables.]
)

#figure(
  placement: auto,
  text(size: 7.9pt, table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto),
    align: (left, left, right, right, right, right, right, right),
    inset: 3.6pt,
    stroke: (x: none, y: 0.5pt + luma(190)),
    fill: (_, row) => if row == 0 { luma(236) } else if calc.odd(row) { white } else { luma(249) },
    table.header([*Dataset*], [*Design*], [*N*], [*Cens.*], [*True $p$*], [*Zero-Error $p$ Range*], [*$Delta Z$*], [*Efron HR Range*]),
    ..cohort.trials.sorted(key: r => -r.delta_Z).slice(0, 14).map(r => (
      r.display_name,
      r.design,
      str(r.n_total),
      str(r.censor_rate_pct) + "%",
      fmt5(r.true_p),
      "[" + fmt5(r.p_min_arb) + ", " + fmt5(r.p_max_arb) + "]",
      fmt4(r.delta_Z),
      "[" + fmt3(r.hr_min) + ", " + fmt3(r.hr_max) + "]",
    )).flatten()
  )),
  caption: [Exact zero-curve-error (`0.0000` KM discrepancy, exact 5-tick risk table) structural ambiguity across real survival cohorts (top 14 by $Delta Z$ of 19 audited; full 19-cohort receipt table in accompanying JSON). Highlight: Mayo Clinic FLC cohort (`N = 7,874`, true $p = 0.05072$) crosses $alpha = 0.05$ (`[0.04273, 0.05597]`) at zero pixel error; Mayo PBC (`[0.898, 1.001]`) and Laryngeal Cancer (`[0.984, 1.184]`) cross $"HR" = 1.0$.]
)

Across all #cohort.zero_curve_error_cohort_count cohorts, the median 5-tick zero-curve-error log-rank width is *$Delta Z = #cohort.median_delta_Z$* (maximum *$#cohort.max_delta_Z$* in the Kidney Catheter cohort, shifting $p$ `4.17x` from `0.0699` to `0.2918`, and `0.6040` in the Mayo PBC randomized trial where Efron HR crosses `1.0` from `0.898` to `1.001`). In the large Mayo Clinic FLC observational cohort (`N = 7,874`, `72.5%` censored), true IPD yields $p = 0.05072$ (non-significant), whereas exact zero-curve-error censoring ambiguity spans *$[0.04273, 0.05597]$*---*crossing $alpha = 0.05$ with literally zero digitization error*.

= Regime II: Raw-Figure CP-SAT + Arb Audit of Published Curves

In real secondary meta-analyses, analysts face *both* structural censoring non-identifiability and sub-pixel raster quantization error. To measure admissible survival conclusions *directly against the raw digitized published curves* (without measuring tolerances against an already-shifted baseline), we developed an exact OR-Tools CP-SAT bilinear integer solver (`km-bounds`) enforcing: (i) exact integer event/censor conservation, (ii) *exact match* to every printed risk-table count $R_a (tau_m)$, and (iii) direct maximum deviation $max_t |S_a (t) - S_a^"raw" (t)| lt.eq epsilon_"raw"$ against the raw digitized figure coordinates, followed by exact rational `Fraction` KM verification, Efron Cox MLE, and rigorous `Arb` $chi^2_1$ tail evaluation. Because CP-SAT searches extremal hazard/event objectives paired with zero-error cross-arm censoring shifts, every Regime II interval is a *verified inner bound (attained admissible range)*: both endpoints are witnessed by explicit, independently replayable integer patient tables, so the true global admissible range can only be at least as wide.

We audited three published clinical curve comparisons: two recent open-access PMC `IPDfromKM` pooled survival meta-analyses (Awashra et al., 2027, `PMC13839137`, Fig. 2b; Tajè et al., 2026, `PMC13050068`, Fig. 5A Subtotal vs. Thymomectomy) plus the canonical CRAN `IPDfromKM` benchmark coordinates for Bonner et al. (*NEJM*, 2006; `Radiationdata`, `N = 424`), verifying all raw pixel extractions via visual overlays:

#figure(
  placement: auto,
  text(size: 7.9pt, table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, left),
    inset: 3.8pt,
    stroke: (x: none, y: 0.5pt + luma(190)),
    fill: (_, row) => if row == 0 { luma(236) } else if calc.odd(row) { white } else { luma(249) },
    table.header([*Published Comparison*], [*Pub. $p$*], [*Raw Tol.*], [*Attained $p$ Range*], [*Efron HR Range*], [*Pub $p$ In / Flips*]),
    [Awashra 2027 (`PMC13839137`)\ SGLT2i AF Ablation (N=338)], str(a138.published_logrank_p), [`0.75 pp`],
      "[" + fmt4(b138.p_min_arb) + ", " + fmt4(b138.p_max_arb) + "]",
      "[" + fmt3(b138.hr_efron_at_min_p) + ", " + fmt3(b138.hr_efron_at_max_p) + "]",
      [*Yes / FLIPS*],
    [Tajè 2026 (`PMC13050068`)\ Subtotal vs Thymom. (N=212)], str(a130.published_logrank_p), [`1.25 pp`],
      "[" + fmt4(b130.p_min_arb) + ", " + fmt4(b130.p_max_arb) + "]",
      "[" + fmt3(b130.hr_efron_at_max_p) + ", " + fmt3(b130.hr_efron_at_min_p) + "]",
      [*Yes / FLIPS*],
    [Bonner *NEJM* 2006 (`IPDfromKM`)\ RT vs RT+Cetuximab (N=424)], str(abon.published_logrank_p), [`1.50 pp`],
      "[" + fmt4(bbon.p_min_arb) + ", " + fmt4(bbon.p_max_arb) + "]",
      "[" + fmt3(bbon.hr_efron_at_min_p) + ", " + fmt3(bbon.hr_efron_at_max_p) + "]",
      [*Yes / FLIPS*],
  )),
  caption: [Raw-figure CP-SAT + `Arb` attained admissible ranges (verified inner bounds) across two published PMC `IPDfromKM` comparisons and the canonical CRAN `IPDfromKM` Bonner *NEJM* 2006 coordinates. Every witness matches all printed risk-table counts identically, stays strictly inside the stated raw-figure tolerance (`0.62--0.71 pp`, `0.61--1.09 pp`, and `1.37--1.41 pp` actual max deviation), contains the published $p$-value, and crosses $alpha = 0.05$.]
)

#figure(
  image("figures/fig2_pmc_flips.png", width: 97%),
  caption: [Attained admissible `Arb` log-rank $p$-value ranges (verified inner bounds) crossing $alpha = 0.05$ across Mayo Clinic `flchain` (exact `0.00 pp` curve error) and all three raw-figure CP-SAT audits. Open circles denote the published or true-IPD point $p$-value (contained inside every interval).]
)

Three empirical findings stand out immediately:

1. *Complete Direction & Significance Reversal (`PMC13839137` Fig. 2b — Awashra et al., 2027):* Pooling three trials of SGLT2 inhibitors after atrial-fibrillation catheter ablation via `IPDfromKM`, the paper reports a post-30-day landmark benefit (`Log-rank P = 0.038`, `HR = 0.58, 95% CI [0.34--0.98]`). Because one constituent trial ends follow-up at day 90, the risk table contains a 153-patient censoring cliff (`150 -> 69` Control, `158 -> 83` SGLT2i) between days 60 and 90 without printed censor ticks. Directly within `0.75 pp` of the raw published pixels (actual max raw deviation `0.62--0.71 pp`, honoring all 12 risk-table checkpoints identically), admissible integer patient tables span $p in [#fmt4(b138.p_min_arb), #fmt4(b138.p_max_arb)]$ (containing `0.038`) and flip Efron HR from protective #fmt3(b138.hr_efron_at_min_p) (95% CI `[0.32--0.93]`) to harmful #fmt3(b138.hr_efron_at_max_p) (95% CI `[0.96--2.27]`).
2. *Sparse-Event Uncertainty (`PMC13050068` Fig. 5A — Tajè et al., 2026, Subtotal vs. Thymomectomy):* Using a unified single-arm baseline matching raw pixels to `0.49 pp` on both arms (`11` exact risk-table checkpoints), published `p = 0.029` falls inside the `1.25 pp` raw-figure attained admissible range $p in [#fmt4(b130.p_min_arb), #fmt4(b130.p_max_arb)]$ (actual max raw deviation `0.61--1.09 pp`), while the Efron HR 95% CI shifts from `[4.73--65.16]` to `[0.80--8.42]`, crossing `1.00`. (Because our CP-SAT solver produces verified inner bounds, showing that `p_max > 0.05` proves fragility; we do *not* claim an outer proof of non-flipping at tighter tolerances.)
3. *Benchmark Sensitivity on Bonner NEJM 2006 (`IPDfromKM` `Radiationdata`):* Even on the textbook head-and-neck oncology dataset bundled inside CRAN `IPDfromKM` (`N = 424`, published `p = 0.0112`, `HR = 0.74`), admissible integer tables matching all 6 risk-table checkpoints identically within `1.50 pp` of the raw digitized coordinates (actual max raw deviation `1.37--1.41 pp`) span $p in [#fmt4(bbon.p_min_arb), #fmt4(bbon.p_max_arb)]$ (containing `0.0112`, crossing `0.05`) and Efron HR `[0.657 (0.51--0.85), 0.775 (0.60--1.01)]`.

= Quantitative Reporting Remedy & Independent Verification

How can clinical journals and reporting guidelines (*CONSORT*, *PRISMA-IPD*) close this gap? Across our #(cohort.zero_curve_error_cohort_count)-cohort benchmark, doubling risk-table density from 5 ticks to 10 ticks reduces median zero-curve-error $Delta Z$ by *#(cohort.median_reduction_5_to_10_pct)%* (#cohort.median_delta_Z to #cohort.median_delta_Z_ticks_10), and 20 ticks cuts it by *#(cohort.median_reduction_5_to_20_pct)%* (to #(cohort.median_delta_Z_ticks_20); Figure 1b). However, nonzero structural ambiguity persists whenever opposing-arm events occur between risk checkpoints. Only publishing machine-readable event and censoring timestamps (or interval censoring counts alongside every risk checkpoint) drives $Delta Z -> 0.0000$ identically.

*Independent Verification.* All 11 theorems in `KMBounds.NonIdentifiability` compile cleanly in Lean 4.33.1 with zero `sorry`, strictly standard axioms, and standalone `leanchecker` exit code `0`. In addition, an independent clean-room second verifier (implemented separately from `km_bounds.py` and `pmc_digitize_and_cpsat.py`) independently replayed the Lean build, the 2-tick and smooth 5-tick tie-free corollaries, Mayo `flchain`, and all three frozen raw-figure witness JSONs, verifying `0` discrepancies on exact KM curves, risk-table counts, raw-pixel deviation ceilings, exact rational Mantel--Haenszel $U, V, Z^2$, `Arb` $p$-value intervals, and Efron Cox MLEs.

= Limitations and Reproducibility

First, Regime II CP-SAT bounds are *verified inner bounds* (attained admissible ranges) rather than global outer proofs; non-crossing of $alpha = 0.05$ by an inner search would not by itself prove robustness, whereas every reported crossing is constructively witnessed by replayable integer patient data. Second, visible censoring tick marks (present in `PMC13050068` though absent in `PMC13839137`) provide partial censoring localization if reliably digitized; integrating tick-location constraints into `km-bounds` is a natural extension. Third, our analysis applies exclusively to *secondary survival reconstructions* from aggregate KM graphics and risk tables, never to primary trials analyzed from original patient-level records. All Lean proofs, dataset manifests, raw pixel overlays, frozen witness tables, and audit scripts reproduce offline via:
```bash
lake build KMBounds && lake env leanchecker KMBounds.NonIdentifiability
python3 src/km_bounds.py && python3 src/pmc_digitize_and_cpsat.py
```

= References

#set par(hanging-indent: 1.4em, leading: 0.48em)
#text(size: 8.6pt)[
Awashra, A., Balbaa, E., Emara, A., Hamed, B., et al. (2027). SGLT2 inhibitors after catheter ablation for atrial fibrillation: A reconstructed Kaplan--Meier individual patient data meta-analysis. *Endocrinology, Diabetes & Metabolism*, `PMC13839137`, DOI: `10.1002/edm2.70357`.

Bonner, J. A., Harari, P. M., Giralt, J., et al. (2006). Radiotherapy plus cetuximab for squamous-cell carcinoma of the head and neck. *New England Journal of Medicine*, 354(6), 567--578.

Cox, D. R. (1972). Regression models and life-tables. *Journal of the Royal Statistical Society: Series B*, 34(2), 187--220.

Efron, B. (1977). The efficiency of Cox's likelihood function for censored data. *Journal of the American Statistical Association*, 72(359), 557--565.

Guyot, P., Ades, A. E., Ouwens, M. J., & Welton, N. J. (2012). Enhanced secondary analysis of survival data: Reconstructing the data from published Kaplan--Meier survival curves. *BMC Medical Research Methodology*, 12, 9.

Johansson, F. (2017). Arb: Efficient arbitrary-precision midpoint-radius interval arithmetic. *IEEE Transactions on Computers*, 66(8), 1281--1292.

Kaplan, E. L., & Meier, P. (1958). Nonparametric estimation from incomplete observations. *Journal of the American Statistical Association*, 53(282), 457--481.

Liu, N., Zhou, Y., & Lee, J. J. (2021). IPDfromKM: Reconstruct individual patient data from published Kaplan--Meier survival curves. *BMC Medical Research Methodology*, 21, 111.

Mantel, N. (1966). Evaluation of survival data and two new rank order statistics arising in its consideration. *Cancer Chemotherapy Reports*, 50(3), 163--170.

de Moura, L., & Ullrich, S. (2021). The Lean 4 theorem prover and programming language. *CADE-28*, LNCS 12699, 625--635.

Perron, L., & Didier, F. (2024). OR-Tools CP-SAT Solver. Google Research.

Saluja, R., Cheng, S., Delos Santos, K. A., & Chan, K. K. W. (2019). Estimating hazard ratios from published Kaplan--Meier survival curves: A methods validation study. *Research Synthesis Methods*, 10(3), 465--475.

Tajè, R., Gallina, F., Alessandrini, G., Guerrera, F., et al. (2026). Oncological outcomes of complete versus limited thymectomy in early stage thymic epithelial tumors: A reconstructed IPD meta-analysis. *JTO Clinical and Research Reports*, `PMC13050068`, DOI: `10.1016/j.jtocrr.2026.100954`.

Wei, Y., & Royston, P. (2017). Reconstructing time-to-event data from published Kaplan--Meier curves. *The Stata Journal*, 17(4), 786--802.
]
