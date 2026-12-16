# KM-Bounds — Journal Submission Cover Letter Draft (Staged Only, Never Auto-Submitted)
# Target venues: BMJ (Research Methods & Reporting) / Statistics in Medicine / Research Synthesis Methods

Dear Editors,

Please consider our methodological manuscript, "Exact Censoring Non-Identifiability in Reconstructed Kaplan-Meier Survival Analyses: Formal Proofs in Lean 4 and Empirical Audit of Published Curves," for publication in Research Methods & Reporting / Statistics in Medicine / Research Synthesis Methods.

Secondary meta-analyses increasingly reconstruct individual patient data (IPD) from published Kaplan-Meier plots and risk tables using Guyot-type algorithms (such as IPDfromKM and ipdfc) and report single-point log-rank p-values and Cox hazard ratios. Standard quality checks verify only whether the reconstructed dataset matches the published curve and risk table closely.

Our paper proves that arm-wise curve and risk-table fidelity does not identify two-arm survival tests, even at literally zero digitization error. Censoring times falling between consecutive own-arm events inside a risk-table interval leave that arm's Kaplan-Meier curve and risk table unchanged while altering its at-risk denominator during opposing-arm events. Our main clinical and methodological findings are:

1. Identical curves can produce opposite significant winners, even under realistic clinical reporting. Beyond an elementary constructive proof, we exhibit a tie-free continuous-time witness with a smooth 5-tick risk table (500 -> 379 -> 258 -> 137 -> 16 across 5 time ticks, 268 distinct event times, zero ties, and 0.0000 Kaplan-Meier curve discrepancy) in which two admissible datasets yield opposite significant verdicts (p = 0.0211, Efron HR 0.751 [0.588-0.959] vs. p = 0.0279, Efron HR 1.310 [1.029-1.667]).
2. Zero-error censoring ambiguity crosses alpha = 0.05 on real survival cohorts. Across 19 canonical independent-subject survival cohorts (8 RCTs, 10 observational cohorts, 1 digitized baseline; excluding paired-eye designs), median 5-tick zero-curve-error log-rank ambiguity is Delta Z = 0.2255 (up to 0.7583), and Mayo Clinic flchain (N = 7,874, true p = 0.05072) spans [0.04273, 0.05597] at zero pixel error.
3. Published curve reconstructions cross alpha = 0.05 within tight raw-figure tolerances. Using exact integer constraint programming (OR-Tools CP-SAT) paired with arbitrary-precision Arb interval arithmetic directly against raw digitized curves, we construct replayable integer IPD witnesses matching every printed risk-table count that contain the published p-value and cross alpha = 0.05 across Awashra et al. (2027, PMC13839137, 0.75 pp raw tolerance: p in [0.0225, 0.5492], Efron HR flipping 0.546 to 1.478), Taje et al. (2026, PMC13050068, 1.25 pp raw tolerance: p in [0.0000, 0.1000]), and canonical CRAN IPDfromKM Bonner NEJM 2006 coordinates (1.50 pp raw tolerance: p in [0.0014, 0.0542]).
4. Actionable reporting remedy for CONSORT and PRISMA-IPD. Expanding risk tables from 5 to 20 ticks cuts median zero-error ambiguity by 46.5%, and reporting interval censoring counts or machine-readable censoring timestamps drives structural ambiguity to zero.

Our manuscript explicitly scopes every finding to secondary survival reconstructions from published aggregate graphics and risk tables, never questioning primary trials analyzed from original patient-level records. To guarantee mathematical rigor without burdening clinical readers, the formal Lean 4.33.1 proof suite (11 machine-verified theorems under standard axioms only) and independent clean-room verification receipts are provided as an open-source Apache-2.0 companion appendix.

This work has been staged as an open preprint (DOI: https://doi.org/10.5281/zenodo.25271863; code and witnesses at https://github.com/hamiltoneyeinc/km-bounds), is not under consideration elsewhere, and involves no human-subjects data beyond publicly archived aggregate plots and de-identified benchmark datasets. I have no conflicts of interest to declare.

Thank you for your time and consideration.

Sincerely,

Christopher Hamilton, O.D.
Independent Clinical Researcher
ORCID: 0009-0007-5367-8615
Email: christopherhamiltonresearch@gmail.com
Portfolio: https://hamiltoneyeinc.github.io/
