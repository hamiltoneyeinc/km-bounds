# KM-Bounds: Exact Censoring Non-Identifiability in Reconstructed Kaplan–Meier Survival Analyses

**Preprint (not yet peer reviewed) — v1.0.0 (December 2026)**
**Author:** Christopher Hamilton, O.D. (ORCID [`0009-0007-5367-8615`](https://orcid.org/0009-0007-5367-8615))
**License:** Apache-2.0

## Summary

Secondary survival meta-analyses frequently reconstruct synthetic individual patient data (IPD) from published Kaplan–Meier (KM) curves and risk tables (Guyot et al. 2012, `ipdfc`, `IPDfromKM`) and report single-point log-rank $p$-values and Cox hazard ratios. **KM-Bounds** proves mathematically in Lean 4.33.1 and verifies empirically via exact rational arithmetic, arbitrary-precision `Arb` interval arithmetic, and OR-Tools CP-SAT that two-arm survival tests are **structurally non-identifiable even at 0.0000 curve error**.

> **Scope Clarification:** All results apply strictly to *secondary survival reconstructions* derived solely from aggregate KM curves and printed risk tables. They do not imply error in original primary clinical trials analyzed from patient-level IPD.

### Key Verified Results
- **Lean 4.33.1 Formal Proof Suite (`lean_km/KMBounds/NonIdentifiability.lean`):** 11 theorems, zero `sorry`, strictly standard axioms (`{propext, Classical.choice, Quot.sound}`), standalone `leanchecker` exit `0`. Includes exact product-limit invariance, a global Mantel–Haenszel numerator sandwich theorem, and a constructive `N = 100`/arm opposite-significant-winner theorem (`0.0000` curve error: `p = 0.0022` favoring Arm 1 vs. `p = 2.07e-7` favoring Arm 0).
- **Smooth 5-Tick Tie-Free Continuous-Time Corollary (`N = 500`/arm):** With a smooth 5-tick risk table (`500 -> 379 -> 258 -> 137 -> 16` at `t = {0, 2, 4, 6, 8}`), `268` distinct event times, `0` ties, and `0.0000` curve error, admissible datasets still reverse both significance and Efron Cox HR (`p = 0.0211, HR = 0.751 [0.588, 0.959]` vs. `p = 0.0279, HR = 1.310 [1.029, 1.667]`).
- **Regime I (19 Canonical Independent-Subject Survival Cohorts, Exact `0.0000` Curve Error):** `8` RCTs, `10` observational cohorts, `1` canonical digitized baseline (paired-eye `survival/diabetic` excluded). Median 5-tick ambiguity `ΔZ = 0.2255` (max `0.7583`), with Mayo Clinic `flchain` (`N = 7,874`, true `p = 0.05072`) crossing `α = 0.05` (`p ∈ [0.04273, 0.05597]`) at zero pixel error. Expanding risk tables to 20 ticks cuts median `ΔZ` by `46.5%`.
- **Regime II (Raw-Figure CP-SAT + Arb Audits, Verified Inner Bounds, `Arb` radius `< 10^-40`):** Every witness matches all printed risk-table counts identically, stays within the stated raw-figure tolerance, contains the published `p`-value, and crosses `α = 0.05`:
  - Awashra et al. (2027, `PMC13839137`, Fig. 2b, `0.75 pp` raw tol): `p ∈ [0.0225, 0.5492]`, Efron HR flips `0.546` to `1.478`.
  - Tajè et al. (2026, `PMC13050068`, Fig. 5A Subtotal vs. Thymomectomy, `1.25 pp` raw tol): `p ∈ [0.0000, 0.1000]`.
  - Bonner *NEJM* 2006 / CRAN `IPDfromKM` `Radiationdata` (`1.50 pp` raw tol): `p ∈ [0.0014, 0.0542]`.

## Repository Contents
- `paper/paper.pdf` and `paper/paper.typ`: 6-page preprint bound directly to verified JSON receipts.
- `lean_km/`: Lean 4.33.1 project (`KMBounds/NonIdentifiability.lean`).
- `src/`: Portable Python scripts (`km_bounds.py`, `pmc_digitize_and_cpsat.py`, `make_figures.py`).
- `results/`: Pinned JSON receipts (`zero_error_cohort_audit.json`, `pmc_cpsat_audit.json`, frozen replayable integer witness JSONs, and clean-room verification receipt).
- `data/`: SHA-256 dataset manifest (`rdatasets_manifest.json`).
- `launch/`: Stage-ready proof card, drafts, checklist, and dry-run-default launcher.

## Quick Offline Reproduction
```bash
cd lean_km && lake build KMBounds && lake env leanchecker KMBounds.NonIdentifiability
cd .. && python3 src/km_bounds.py && python3 src/pmc_digitize_and_cpsat.py
```
