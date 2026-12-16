# KM-Bounds — Biostats & Meta-Research Community Post Draft (Staged Only, Never Auto-Posted)
# Suitable for Datamethods.org / Cochrane Methods / Biostatistics discussion forums

## Title
Structural Censoring Non-Identifiability in Reconstructed Kaplan–Meier Survival Analyses (`km-bounds`)

## Body

When secondary meta-analyses reconstruct IPD from published Kaplan–Meier curves and risk tables (Guyot et al. 2012, `ipdfc`, `IPDfromKM`), validation usually checks whether the single heuristic reconstruction matches the printed curve (e.g., RMSE < 0.01) and risk table.

In a new preprint (not yet peer reviewed) and open-source tool (`km-bounds`, Apache-2.0), we show why curve fidelity alone does not identify two-arm test statistics — even at **literally zero curve error (`0.0000` discrepancy at every time $t$)** and exact risk-table agreement:

1. **Mechanism:** Censoring times occurring between consecutive own-arm events inside a risk-table interval leave that arm's KM product-limit curve and risk table completely invariant, yet directly shift that arm's at-risk count $n_a(t')$ at every opposing-arm event time $t'$.
2. **Smooth 5-tick tie-free counterexample (`0.0000` KM error):** To show this is neither a tied-event artifact nor a degenerate 2-tick artifact, we construct two tie-free datasets (`N = 500`/arm, 268 distinct event times, risk table `500 -> 379 -> 258 -> 137 -> 16` at `t = {0, 2, 4, 6, 8}`) with strictly identical KM curves that produce opposite statistically significant winners:
   - Dataset A: `p = 0.0211`, Efron `HR = 0.751` (95% CI `[0.588, 0.959]`)
   - Dataset B: `p = 0.0279`, Efron `HR = 1.310` (95% CI `[1.029, 1.667]`)
3. **Zero-error audit across 19 canonical independent-subject survival cohorts** (`8` RCTs, `10` observational cohorts, `1` digitized baseline; paired-eye `survival/diabetic` explicitly excluded): median 5-tick ambiguity is `ΔZ = 0.2255` (max `0.7583` in `KMsurv/kidney`), and Mayo Clinic `flchain` (`N = 7,874`, true `p = 0.05072`) crosses `alpha = 0.05` (`p in [0.04273, 0.05597]`) at `0.0000` curve error.
4. **Raw-figure CP-SAT + Arb inner bounds on published curves:** Measuring tolerances directly against raw digitized pixels (with every endpoint witnessed by an independently replayable integer IPD table matching every printed risk count):
   - Awashra et al. (2027, `PMC13839137`, Fig. 2b, pub `p = 0.038`): at `0.75 pp` raw tolerance, `p in [0.0225, 0.5492]`, Efron `HR` flips from `0.546` to `1.478`.
   - Tajè et al. (2026, `PMC13050068`, Fig. 5A Subtotal vs. Thymomectomy, pub `p = 0.029`): at `1.25 pp` raw tolerance, `p in [0.0000, 0.1000]`.
   - Bonner *NEJM* 2006 (CRAN `IPDfromKM::Radiationdata`, pub `p = 0.0112`): at `1.50 pp` raw tolerance, `p in [0.0014, 0.0542]`.
5. **Reporting remedy:** Expanding risk tables from 5 to 10 ticks cuts median zero-error `ΔZ` by `26.7%`, and 20 ticks cuts it by `46.5%`, while publishing interval censoring counts or timestamps drives `ΔZ` to `0.0000`.

*Formal verification appendix:* The product-limit invariance lemma, global Mantel–Haenszel numerator sandwich theorem, and a constructive `N = 100`/arm opposite-winner theorem (`p = 0.0022` vs. `p = 2.07e-7`) are machine-verified in Lean 4.33.1 (`11` theorems, standard axioms only, `leanchecker` exit 0), and all empirical witnesses pass an independent clean-room replay with `0` discrepancies.

*Scope:* This applies strictly to secondary reconstructions from aggregate KM graphics and risk tables, never to primary trials analyzed from original patient-level IPD.

Preprint DOI: https://doi.org/10.5281/zenodo.25271863
Code, Lean proofs & frozen witnesses (Apache-2.0): https://github.com/hamiltoneyeinc/km-bounds
Summary: https://hamiltoneyeinc.github.io/posts/km-bounds-20261216/

Would appreciate biostatistics feedback on integrating digitized censoring tick-mark constraints where printed and proposing concrete PRISMA-IPD reporting tables.
