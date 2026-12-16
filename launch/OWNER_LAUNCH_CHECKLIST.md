# Owner Launch Checklist — KM-Bounds

All files for **KM-Bounds** are tested, hash-verified, and staged locally. Nothing has been pushed, uploaded, rebranded, posted, or emailed.

- **Monetization Track:** Open authority release (`OPEN_AUTHORITY_ONLY`). Zero patent hold. Zero commercial outreach emails.
- **License:** Apache-2.0 (open code, frozen integer witnesses, and Lean 4.33.1 proofs).

## 1. Identity and Attribution Pre-Flight (Shared With KernelHackAudit)

1. **Rebrand your X profile:** Follow `shared/x_rebrand_packet.md` to set your display name to `Christopher Hamilton, O.D.`, choose a real-name handle replacing `@christo54708904`, add your bio, and link `https://hamiltoneyeinc.github.io/`.
2. **Sync Zenodo and ORCID:** Follow `shared/attribution_fix_packet.md` to tag your 26 older Zenodo deposits with ORCID `0009-0007-5367-8615`, enable DataCite Auto-Update on ORCID, and claim OpenAlex profile `A5138658140` to remove the two unrelated UK records.
3. **Optional OpenAlex follow-up:** If OpenAlex does not refresh within 7 days after tagging your Zenodo deposits, review and manually send the single staged draft in `gmail-hamiltonresearch` to `team@ourresearch.org` (Draft ID `r-7757610251321746438`).

## 2. One-Command Dry-Run Check (Zero Network Calls)

Run this command to verify file hashes, launch safety guards, and staged drafts locally:

```bash
bash launch/launch_km_bounds.sh --dry-run
```

## 3. One-Command Live Launch (Requires Your Explicit Approval)

When you approve going live, run this single command. It verifies every SHA-256 hash, creates and pushes `hamiltoneyeinc/km-bounds` with release `v1.0.0`, verifies HTTP 200 on the raw PDF, mints the permanent Zenodo DOI, and writes the minted DOI into `site-update-km-bounds/` and every staged draft automatically:

```bash
bash launch/launch_km_bounds.sh --execute --confirm-owner-launch
```

## 4. Post-DOI Publishing and Journal Steps (Manual, In Order)

1. **Confirm live links:** Open the minted Zenodo record and the GitHub `v1.0.0` release PDF and confirm both load cleanly.
2. **Sync website:** Confirm `https://hamiltoneyeinc.github.io/posts/km-bounds-20261216/` displays the hydrated Zenodo DOI and visual proof card.
3. **Submit to a target methods journal:** Use the hydrated cover letter in `launch/draft_journal_cover_letter.md` to submit the preprint to *BMJ* (Research Methods & Reporting), *Statistics in Medicine*, or *Research Synthesis Methods*.
4. **Post X visual thread (3–4 days after KernelHackAudit, 9:00–11:00 AM ET):** Copy the hydrated Root Post from `launch/draft_x_thread.md`, attach `launch/proof_card_km_bounds.png`, keep zero URLs in the Root Post, and post Reply 1 with the GitHub and Zenodo DOI links.
5. **Share with biostatistics and meta-research venues:** Review and manually submit the hydrated drafts in `launch/draft_biostats_community.md` (Datamethods / Cochrane Methods) and `launch/draft_retraction_watch_tip.md` (Retraction Watch editorial desk).
