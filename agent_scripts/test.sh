#!/bin/bash

# Run the Cactus regression testsuite for the `mcnux` configuration. Tests are
# discovered per ThornList thorn from MCNuX/test/ (specs/build-and-integration.md
# [MCNX-BLD-05]: the whole suite is keyed to the MCNuX thorn).
#
# Two discovery guards make a broken discovery fail instead of reading green
# (specs/verification-suite-design.md [MCNX-VER-01] and its discovery rule):
#   - layout check: MCNuX/test/ is the only harness test directory in this
#     repo; any other <thorn>/test directory (e.g. TestMCNuX/test) fails
#     before the harness runs;
#   - discovery floor: the run fails unless the harness passed at least one
#     MCNuX test per MCNuX/test/*.par file, so a zero-test run or a parfile
#     whose golden dir is missing (the harness silently skips it) fails.
# A third guard runs after a green harness run, because the harness also
# passes a produced file with one extra data row, an output its golden dir
# lacks, an empty golden dir ("0 files identical"), and a produced file with
# more columns than its golden:
#   - file/row/column floor (agent_scripts/golden_floor.sh): per test, the
#     produced and golden *.tsv sets must be equal and each file must have the
#     same number of data rows and the same column count (header fields and
#     data-row fields, TAB-separated) on both sides; a golden dir without any
#     *.tsv fails. The same script audits the statistical tables
#     (*stats*_diag*.tsv, golden and produced): the z column is last, finite
#     and within |z| <= 4 in every row ([MCNX-VER-07]). It also requires the
#     golden dirs that are one capture (its golden_pairs list:
#     trp-alpha-limit-relabeled <- -explicit, the ghost-fold twobox <- onebox
#     pairs) to be byte-identical, golden against golden ([MCNX-VER-06]).
#     MCNX_TEST_CAPTURE=yes (literal "yes", never set in CI) permits exactly
#     that empty golden dir, for the deliberate capture step of a new test,
#     and nothing else.
# The single-test command (CCTK_TESTSUITE_RUN_TESTS=... make mcnux-testsuite)
# bypasses this script and with it all three guards: run
# ./agent_scripts/golden_floor.sh <name> standalone after it.

if [ -z "${CACTUSX:-}" ]; then
  echo "✗ missing required env var: CACTUSX" >&2
  exit 1
fi

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
log="$CACTUSX/last-test-mcnux.log"
summary="$CACTUSX/TEST/mcnux/summary.log"

# Layout check: every */test directory of this repo other than MCNuX/test is
# a second harness test home. Other ThornList thorns (e.g. CarpetX) live
# outside this repo and are deliberately not scanned.
stray=""
for d in "$repo"/*/test; do
  [ -d "$d" ] || continue
  [ "$d" = "$repo/MCNuX/test" ] && continue
  stray="$stray $d"
done
if [ -n "$stray" ]; then
  echo "✗ test: harness test dir outside MCNuX/test/ ([MCNX-BLD-05]):$stray" >&2
  exit 1
fi

# Parfile count, taken from the files (an unmatched glob counts as 0)
npar=0
for p in "$repo"/MCNuX/test/*.par; do
  [ -f "$p" ] && npar=$((npar + 1))
done
if [ "$npar" -eq 0 ]; then
  echo "✗ test: no parfiles found in $repo/MCNuX/test/" >&2
  exit 1
fi

# A make that exits 0 without rewriting the summary must not be judged on
# the summary of an earlier run
rm -f "$summary"

# PROMPT=no makes RunTest.pl take the default answer for every prompt,
# so the testsuite runs non-interactively regardless of TTY
if ! (
  cd "$CACTUSX" &&
  make mcnux-testsuite PROMPT=no
) > "$log" 2>&1; then
  echo "--- last 40 lines ---"
  tail -40 "$log"
  echo "✗ testsuite run failed — full log: $log" >&2
  exit 1
fi

# Discovery floor. "Number failed -> 0" alone would read as green when
# discovery is broken, so the success branch also requires a numeric passed
# count, a nonzero number of tests run, and at least one passed MCNuX test
# per MCNuX/test/*.par file. In this branch nothing failed, so tests run
# equals tests passed (the count includes tolerance-only passes). The
# comparison is "<", not "!=": the MCNuX entries are counted on their own, so
# tests from another ThornList thorn neither offset a missing MCNuX test nor
# trip the floor.
if [ -f "$summary" ] && grep -Eq 'Number failed *-> *0' "$summary"; then
  npassed=$(grep -E 'Number of tests passed' "$summary" | grep -oE '[0-9]+' | head -1)
  nmcnux=$(awk '/Tests passed:/{f=1;next} f && /^=+/{exit} f && /\(from MCNuX\)/{n++} END{print n+0}' "$summary")
  if ! [[ "$npassed" =~ ^[0-9]+$ ]]; then
    echo "✗ test failed (no 'Number of tests passed' count in $summary) — full log: $log" >&2
    exit 1
  fi
  if [ "$npassed" -eq 0 ] || [ "$npassed" -lt "$npar" ] || [ "$nmcnux" -lt "$npar" ]; then
    echo "✗ test: discovery floor not met — $npassed tests run ($nmcnux from MCNuX) for $npar parfiles in MCNuX/test/" >&2
    echo "  usual causes: an exported CCTK_TESTSUITE_RUN_TESTS, or a test/<name>.par without its same-named golden dir test/<name>/" >&2
    echo "  summary: $summary, run log: $log" >&2
    exit 1
  fi
  # File/row/column floor: all outputs are fresh here. The roots are passed
  # explicitly; the companion prints its own summary and violation list.
  if ! "$repo/agent_scripts/golden_floor.sh" \
      --golden-root "$repo/MCNuX/test" \
      --output-root "$CACTUSX/TEST/mcnux/MCNuX"; then
    echo "  summary: $summary, run log: $log" >&2
    exit 1
  fi
  echo "✓ test ($npassed passed, $nmcnux from MCNuX for $npar parfiles in MCNuX/test/)"
  exit 0
fi

# List failed tests as Thorn/test from the "Tests failed:" section
failed=$(awk '/Tests failed:/{f=1;next} f && /^=+/{exit} f && NF {gsub(/[()]/,""); print $3 "/" $1}' "$summary" 2>/dev/null)
if [ -z "$failed" ]; then
  echo "--- last 40 lines ---"
  tail -40 "$log"
  echo "✗ test failed (could not parse $summary) — full log: $log" >&2
  exit 1
fi

n=$(printf '%s\n' "$failed" | grep -c .)
echo "✗ test: $n failed"
printf '%s\n' "$failed" | head -20
[ "$n" -gt 20 ] && echo "... and $((n - 20)) more (see $summary)"

# Bounded excerpts for the first few failures; read the full per-test
# logs at $CACTUSX/TEST/mcnux/<Thorn>/<test>.log for more
printf '%s\n' "$failed" | head -3 | while IFS=/ read -r thorn test; do
  tlog="$CACTUSX/TEST/mcnux/$thorn/$test.log"
  diffs="$CACTUSX/TEST/mcnux/$thorn/$test.diffs"
  echo "--- $tlog (last 20 lines) ---"
  tail -20 "$tlog" 2>/dev/null || echo "(missing)"
  if [ -s "$diffs" ]; then
    echo "--- $diffs (first 15 lines) ---"
    head -15 "$diffs"
  fi
done

echo "✗ test failed — per-test logs: \$CACTUSX/TEST/mcnux/<Thorn>/<test>.log, run log: $log" >&2
exit 1
