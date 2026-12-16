#!/usr/bin/env bash
# Stage-Ready 1-Command Launch Script for KM-Bounds (OPEN_AUTHORITY_ONLY)
# Dry-run default (zero network calls):
#   bash launch/launch_km_bounds.sh --dry-run
# Live owner launch (requires explicit approval):
#   bash launch/launch_km_bounds.sh --execute --confirm-owner-launch
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
KIT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
BUNDLE_DIR="$(cd "$KIT_DIR/.." && pwd)"
SLUG="km-bounds"
OWNER="hamiltoneyeinc"
AUTHOR_NAME="Christopher Hamilton"
AUTHOR_EMAIL="christopherhamiltonresearch@gmail.com"
POST_URL="https://hamiltoneyeinc.github.io/posts/km-bounds-20261216/"
ZIP_PATH="${BUNDLE_DIR}/${SLUG}-v1.0.0-zenodo.zip"
PDF_PATH="${KIT_DIR}/paper/paper.pdf"
STATE_PATH="${BUNDLE_DIR}/shared/zenodo_state.json"
DESC="Preprint (not yet peer reviewed): KM-Bounds — Exact Censoring Non-Identifiability in Reconstructed Kaplan-Meier Survival Analyses (Lean 4.33.1 + CP-SAT + Arb)."

EXECUTE=0
CONFIRM=0
for arg in "$@"; do
  case "$arg" in
    --dry-run) EXECUTE=0 ;;
    --execute) EXECUTE=1 ;;
    --confirm-owner-launch) CONFIRM=1 ;;
    -h|--help)
      echo "Usage: $0 [--dry-run | --execute --confirm-owner-launch]"
      exit 0
      ;;
    *) echo "ERROR: Unknown argument: $arg" >&2; exit 2 ;;
  esac
done

echo "=== [1/4] Verifying SHA256SUMS and staged Zenodo archive (${SLUG}) ==="
(cd "$KIT_DIR" && sha256sum -c SHA256SUMS >/dev/null)
python3 "${BUNDLE_DIR}/shared/zenodo_and_hydrate.py" \
  --slug "$SLUG" --kit-dir "$KIT_DIR" --zip-path "$ZIP_PATH" --pdf-path "$PDF_PATH" --state-path "$STATE_PATH" --dry-run

if [[ "$EXECUTE" -eq 0 ]]; then
  echo "=== DRY-RUN COMPLETE (ZERO NETWORK CALLS) ==="
  echo "Live launch command (run only after owner approval):"
  echo "  bash $0 --execute --confirm-owner-launch"
  exit 0
fi

if [[ "$CONFIRM" -ne 1 ]]; then
  echo "HUMAN GATE BLOCKED: Pass BOTH --execute AND --confirm-owner-launch." >&2
  exit 3
fi

echo "=== [2/4] Creating/pushing GitHub repository & v1.0.0 release: ${OWNER}/${SLUG} ==="
if ! gh repo view "${OWNER}/${SLUG}" >/dev/null 2>&1; then
  gh repo create "${OWNER}/${SLUG}" --public --description "$DESC" --homepage "$POST_URL"
else
  gh repo edit "${OWNER}/${SLUG}" --description "$DESC" --homepage "$POST_URL"
fi

STAGE="$(mktemp -d "/tmp/gh-pub-${SLUG}.XXXXXX")"
trap 'rm -rf -- "$STAGE"' EXIT
rsync -a --exclude='.git' --exclude='__pycache__' --exclude='launch/launch_*.sh' --exclude='monetization.json' --exclude='launch_pack.json' "$KIT_DIR/" "$STAGE/"
export GIT_TERMINAL_PROMPT=0
git -C "$STAGE" init -b main >/dev/null
git -C "$STAGE" config user.name "$AUTHOR_NAME"
git -C "$STAGE" config user.email "$AUTHOR_EMAIL"
git -C "$STAGE" add -A
git -C "$STAGE" commit -m "Release ${SLUG} v1.0.0 (Preprint — not yet peer reviewed)" >/dev/null
git -C "$STAGE" tag -a v1.0.0 -m "Release ${SLUG} v1.0.0"

REMOTE="https://github.com/${OWNER}/${SLUG}.git"
if ! gh api "repos/${OWNER}/${SLUG}/git/ref/tags/v1.0.0" >/dev/null 2>&1; then
  git -C "$STAGE" push --atomic "$REMOTE" main refs/tags/v1.0.0
else
  echo "Tag v1.0.0 already exists on ${OWNER}/${SLUG}; skipping push idempotently."
fi

if ! gh release view v1.0.0 --repo "${OWNER}/${SLUG}" >/dev/null 2>&1; then
  gh release create v1.0.0 --repo "${OWNER}/${SLUG}" --verify-tag \
    --title "${SLUG} v1.0.0" \
    --notes "Preprint (not yet peer reviewed). 11 Lean 4.33.1 theorems (standard axioms only, leanchecker exit 0), smooth 5-tick tie-free opposite-winner witness, 19-cohort zero-error audit (Mayo flchain 0.00pp flip), and raw-figure CP-SAT + Arb audits on PMC13839137, PMC13050068, and Bonner NEJM 2006." \
    "$ZIP_PATH" "$PDF_PATH"
fi

RAW_PDF_URL="https://raw.githubusercontent.com/${OWNER}/${SLUG}/main/paper/paper.pdf"
CODE="$(curl -sS -o /dev/null -w '%{http_code}' "$RAW_PDF_URL")"
echo "Verified raw PDF HTTP ${CODE}: ${RAW_PDF_URL}"
test "$CODE" = "200"

echo "=== [3/4] Minting permanent Zenodo DOI & auto-hydrating site-update + staged drafts ==="
python3 "${BUNDLE_DIR}/shared/zenodo_and_hydrate.py" \
  --slug "$SLUG" --kit-dir "$KIT_DIR" --zip-path "$ZIP_PATH" --pdf-path "$PDF_PATH" --state-path "$STATE_PATH" \
  --execute --confirm-owner-launch

echo "=== [4/4] Launch complete (manual social posts & journal submission remain owner-gated) ==="
echo "  GitHub:          https://github.com/${OWNER}/${SLUG}"
echo "  Raw PDF:         ${RAW_PDF_URL}"
echo "  Zenodo State:    ${STATE_PATH}"
echo "  Hydrated Site:   ${KIT_DIR}/site-update-${SLUG}/"
echo "  Hydrated Drafts: ${KIT_DIR}/launch/draft_*.md"
