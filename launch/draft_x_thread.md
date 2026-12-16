# KM-Bounds — X Visual Thread Draft (Staged Only, Never Auto-Posted)
# Target launch window: Tuesday–Thursday, 9:00–11:00 AM ET (3–4 days after KernelHackAudit)
# Attachment for Root Post: launch/proof_card_km_bounds.png

Two survival datasets can produce 100% IDENTICAL Kaplan–Meier curves (0.0000 curve error), identical risk tables, and identical event totals — yet yield opposite statistically significant winners:

- Dataset A: p = 0.0022 (Arm 1 wins)
- Dataset B: p = 2.07e-7 (Arm 0 wins)

Not a 2-tick or tied-event edge case: even with a smooth 5-tick risk table (500 -> 379 -> 258 -> 137 -> 16), 268 distinct event times, 0 ties, and 0.0000 KM error, admissible datasets flip from p = 0.021 (HR 0.75) to p = 0.028 (HR 1.31).

What happens on real published survival data?
- Mayo Clinic FLC (N=7,874): crosses p = 0.05 at literally 0.00 pp curve error ([0.0427, 0.0560])
- Published SGLT2i AF ablation IPDfromKM curve (PMC13839137, pub p = 0.038): within 0.75 pp of raw pixels, admissible integer IPD spans p = [0.0225, 0.5492] and flips HR from 0.55 to 1.48
- Canonical Bonner NEJM 2006 IPDfromKM coordinates (pub p = 0.0112): crosses p = 0.05 within 1.50 pp ([0.0014, 0.0542])

Secondary curve reconstructions should report admissible [p_min, p_max] ranges, not fragile single-point p-values.

[ATTACH IMAGE: proof_card_km_bounds.png]

#Biostatistics #MetaResearch

---

Reply 1 (Links + Open Tool):

Open-source `km-bounds` auditor (Apache-2.0), preprint PDF (not yet peer reviewed), replayable integer witnesses, and 11 Lean 4.33.1 formal proofs (`leanchecker` exit 0):

- Preprint DOI: https://doi.org/10.5281/zenodo.25271863
- Code & witnesses: https://github.com/hamiltoneyeinc/km-bounds
- Release notes: https://hamiltoneyeinc.github.io/posts/km-bounds-20261216/

---

Reply 2 (Important Scope Note & Fix):

Important scope note: this does NOT mean the original primary clinical trials (analyzed from real patient-level IPD) were wrong. It applies strictly to *secondary reconstructions* built only from published KM graphics + risk tables.

The fix for CONSORT / PRISMA-IPD: increasing risk tables from 5 to 20 ticks cuts median zero-error ambiguity ΔZ by 46.5%, and publishing interval censoring counts or timestamps drives ΔZ to 0.0000.
