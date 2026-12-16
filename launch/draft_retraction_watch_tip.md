# KM-Bounds — Retraction Watch / Meta-Research Editorial Tip Draft (Staged Only, Never Auto-Posted)
# Non-commercial methodological tip (strictly NOT alleging misconduct or primary-trial error)

Subject: Methodological preprint: Why identical Kaplan–Meier curves can yield opposite significant winners in reconstructed IPD meta-analyses

Hi Ivan and Adam,

I am a practicing optometrist and independent researcher sharing a new methodological preprint (not yet peer reviewed) and open-source auditing tool (`km-bounds`, Apache-2.0) that may interest Retraction Watch readers who follow secondary survival meta-analyses and statistical fragility.

**The core methodological finding (strictly about secondary curve reconstructions — not alleging misconduct or error in primary trials):**
Hundreds of published secondary meta-analyses reconstruct synthetic individual patient data (IPD) from printed Kaplan–Meier curves and risk tables (using Guyot et al. 2012 / `IPDfromKM`) and report single-point log-rank p-values and Cox hazard ratios. We prove mathematically (and verify in Lean 4) that two-arm survival statistics are *structurally non-identifiable* from arm-wise KM curves and risk tables even at **zero digitization error (`0.0000` curve difference)**: unobservable censoring timing inside each risk-table interval shifts the opposing arm's at-risk denominator.

- Even with a smooth 5-tick risk table (`500 -> 379 -> 258 -> 137 -> 16`), 268 distinct event times, zero ties, and `0.0000` KM error, two admissible datasets yield opposite significant winners (`p = 0.0211, HR = 0.75` vs. `p = 0.0279, HR = 1.31`).
- Across 19 canonical independent-subject survival cohorts audited at `0.0000` curve error, Mayo Clinic `flchain` (`N = 7,874`, true `p = 0.0507`) crosses `p = 0.05` (`[0.0427, 0.0560]`) with zero pixel error.
- Auditing three published curve reconstructions directly against raw digitized pixels via OR-Tools CP-SAT + arbitrary-precision `Arb` interval arithmetic produces replayable integer patient tables that match every printed risk-table count and cross `alpha = 0.05` in all three cases:
  1. Awashra et al. (2027, `PMC13839137`, SGLT2i after AF ablation, published `p = 0.038, HR = 0.58`): within `0.75 pp` of the raw figure, admissible integer IPD spans `p = [0.0225, 0.5492]` and reverses the Efron Cox HR from `0.55` to `1.48` (driven by a 153-patient censoring cliff between days 60 and 90).
  2. Tajè et al. (2026, `PMC13050068`, Subtotal vs. Thymomectomy, published `p = 0.029`): within `1.25 pp` of the raw pixels, admissible integer IPD spans `p = [0.0000, 0.1000]` (HR 95% CI crosses `1.00`).
  3. Canonical CRAN `IPDfromKM` Bonner *NEJM* 2006 coordinates (published `p = 0.0112`): within `1.50 pp`, admissible integer IPD spans `p = [0.0014, 0.0542]`.

Again, our paper explicitly emphasizes that this is a structural identifiability limitation of secondary curve reconstruction rather than misconduct or primary-trial error, and quantifies a simple CONSORT / PRISMA-IPD fix (publishing denser risk tables cuts median zero-error ambiguity by 46.5%; publishing interval censoring counts/timestamps eliminates it completely).

Preprint DOI: https://doi.org/10.5281/zenodo.25271863
Open-source tool & replayable witnesses: https://github.com/hamiltoneyeinc/km-bounds
Summary: https://hamiltoneyeinc.github.io/posts/km-bounds-20261216/

Best,
Christopher Hamilton, O.D.
ORCID: https://orcid.org/0009-0007-5367-8615
