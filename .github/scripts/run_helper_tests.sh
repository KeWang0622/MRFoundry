#!/usr/bin/env bash
# Run every skills/*/scripts/test_*.py, each in its own empty folder, and fail if one fails.
# The helpers are the part of the package that users call; a change that breaks one must not merge.
# A test that prints a line starting with SKIPPED left a part unrun (a missing package or module). With the pinned
# requirements nothing is skipped, so a SKIPPED line fails the run too; ALLOW_SKIPS=1 turns that into a notice.
# usage: .github/scripts/run_helper_tests.sh [python]     (from the repository root)
set -u
PY=${1:-python3}
ROOT=$(pwd)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
failed=0
skipped=0
for t in skills/*/scripts/test_*.py; do
  name=$(echo "$t" | tr '/' '_')
  mkdir -p "$TMP/$name"
  start=$(date +%s)
  if (cd "$TMP/$name" && MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 "$PY" -B "$ROOT/$t" > "$TMP/$name.log" 2>&1); then
    echo "PASS $t ($(( $(date +%s) - start )) s)"
    if grep -q '^SKIPPED' "$TMP/$name.log"; then
      skipped=$((skipped + 1))
      grep '^SKIPPED' "$TMP/$name.log" | sed 's/^/    /'
    fi
    # A part that needs an optional tool (KomaMRI, Julia) and did not run: shown, not counted as a failure.
    grep '^NOT CHECKED' "$TMP/$name.log" | sed 's/^/    /'
  else
    failed=$((failed + 1))
    echo "FAIL $t ($(( $(date +%s) - start )) s)"
    tail -n 40 "$TMP/$name.log" | sed 's/^/    /'
  fi
done
if [ "$failed" -gt 0 ]; then
  echo "$failed helper test file(s) failed"
  exit 1
fi
if [ "$skipped" -gt 0 ] && [ "${ALLOW_SKIPS:-0}" != "1" ]; then
  echo "$skipped helper test file(s) skipped a part: install .github/requirements-helper-tests.txt, or set ALLOW_SKIPS=1"
  exit 1
fi
echo "all helper tests passed"
