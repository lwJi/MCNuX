#!/bin/bash

# Per-test golden-file and row floor for the MCNuX regression suite: the
# companion of agent_scripts/test.sh, which calls it after a green harness run.
# It owns the checks the flesh harness does not make
# (specs/verification-suite-design.md [MCNX-VER-01] and its discovery rule,
# specs/build-and-integration.md [MCNX-BLD-05]; the harness itself is consumed
# as-is). The harness passes a test in each of these cases, all reproduced on
# the stock harness:
#   (a) a produced file with one more data row than its golden (a single
#       trailing extra row is not compared);
#   (b) a produced diagnostic output that the test's golden dir lacks (only
#       files present in the golden dir are compared);
#   (c) an empty golden dir ("0 files identical");
#   (d) a produced file with more columns than its golden (the comparison
#       stops at the golden's last field: 28-field outputs read green against
#       23-field goldens).
# It also owns one audit of the committed data itself, the |z| <= 4 clause of
# the statistical-reduction audit (specs/verification-suite-design.md
# "Statistical-reduction audit", realising [MCNX-VER-07]): the harness only
# compares a z-score against its golden to a tolerance, so nothing else fails
# when a golden is captured with a row outside the 4 sigma bar.
# A second audit of the committed data is the pair identity of the golden dirs
# that are one capture (specs/verification-suite-design.md [MCNX-VER-06]; for
# the alpha-limit pair also specs/trapped-regime-treatment.md [MCNX-TRP-05]):
# the harness compares each run with its own golden dir only, so nothing else
# fails when one leg of such a pair is recaptured and its sibling goes stale.
#
# For every <name>.par under the golden root, the golden dir <golden>/<name>/
# is compared with the produced dir <output>/<name>/ (every MCNuX parfile sets
# IO::out_dir = $parfile). The expected set of a test is its committed golden
# dir; there is no manifest. A test fails when
#   - its golden dir or its output dir is missing;
#   - its golden dir holds no *.tsv (c);
#   - a produced *.tsv is absent from the golden dir (b), or a golden *.tsv
#     was not produced;
#   - a file present on both sides differs in its number of data rows (a);
#   - a file present on both sides differs in its column count (d): the field
#     count of its "#" header line, or the set of distinct field counts of its
#     data rows. Either direction fails (appended or dropped column), as does
#     a header-only change and a single ragged row. Fields are split on TAB
#     only (the header reads "# 1:iteration<TAB>2:time..."; splitting on
#     whitespace would count it one wider than its rows). The row widths are
#     compared as a set, so a pure row-count difference is reported once, by
#     the row check. A file with no header on both sides compares equal.
#   - a statistical table, i.e. any *.tsv whose basename matches
#     *stats*_diag*.tsv (in every test, not only the stats-* ones), breaks the
#     z-score floor on either side, golden or produced (the produced side is
#     what is judged on a capture run, while the golden dir is still empty):
#     the last header field does not end in "_z", the file has no data row,
#     or the last field of a data row is not a plain finite number or exceeds
#     4 in absolute value (inclusive bound: z = +-4 passes). A test named
#     stats-* whose golden dir holds *.tsv files but no statistical table
#     fails too. Tables are selected by file name, never by a "_z" header
#     suffix (pk_z, rf_z, ... are coordinates), and z is read as committed:
#     it is not recomputed from the estimate/expected/sigma columns, so the
#     zero-filled iteration-0 rows (sigma = 0, z = 0) pass.
#   - it is a member of a shared-capture pair (the golden_pairs list below)
#     and the two golden dirs are not the same capture: a *.tsv present in
#     both differs in any byte (trailing whitespace and the final newline
#     included), or, for a strict pair, a *.tsv exists in one dir only.
#     trp-alpha-limit-relabeled <- trp-alpha-limit-explicit is strict; the
#     ghost-fold-{driver,emission}-twobox <- -onebox pairs compare the files
#     common to both dirs only. The check fires when either member is
#     selected, reads the partner's golden dir whether or not the partner is
#     selected, reports each pair once and always under the copy's name. A
#     partner golden dir that is missing or holds no *.tsv fails too, unless
#     the partner is itself selected (its own file/row check then reports it).
# Files are matched by path relative to the test dir, recursing into
# subdirectories. Only *.tsv counts (performance.yaml and the like are
# ignored). A data row is a line that is neither blank nor a comment, by the
# harness's own rule ^\s*(["#].*)?$. Between a golden dir and its produced dir
# only file sets, row counts and column counts are compared, never bytes:
# value agreement there is the harness's job, at its tolerance (the two-box
# ghost-fold runs match the one-box capture at tolerance, not bitwise). Bytes
# are compared only golden against golden, for the listed shared-capture
# pairs, and never against a produced output. The only values read are the z
# column of the statistical tables.
#
# Capture switch: MCNX_TEST_CAPTURE=yes (only the literal "yes"; never set in
# CI) permits the deliberate capture step of a new test, i.e. a golden dir
# that exists and holds no *.tsv. Such a test is named on stdout as exempt
# and skips (b) and (c). Nothing else is relaxed: a golden dir with at least
# one *.tsv is checked in full (a partly captured dir fails on (b)), a
# missing golden dir or output dir fails, and every other test is checked.
# For the pair identity: a pair member whose own golden dir holds no *.tsv is
# left to the file/row check (so the exemption above covers it), and under the
# switch a partner golden dir that is missing or holds no *.tsv is skipped
# instead of failing, so a fresh capture leg beside a populated partner stays
# green. Two populated dirs are compared in full, switch or not.
#
# Usage:
#   golden_floor.sh [--golden-root <dir>] [--output-root <dir>] [<name> ...]
# Defaults: <repo>/MCNuX/test and $CACTUSX/TEST/mcnux/MCNuX, all parfiles.
# With names, only those tests are checked (a name without its .par fails).
# The single-test `make mcnux-testsuite` command bypasses test.sh, so run this
# script standalone after it, e.g. `./agent_scripts/golden_floor.sh <name>`.
# The roots are options, not environment, so that nothing exported can point
# the check of test.sh away from the real trees.
#
# Limits: an output absent from BOTH the golden dir and the produced dir (one
# dropped from the parfile before its first capture) cannot be detected here;
# nor can a renamed or reordered column at equal width (header names are not
# compared). The z-score floor covers only the |z| <= 4 clause: that every
# 4 sigma check of the corpus appears in exactly one stats-* golden is not
# checked, nor is z = 0 on the exact-closure rows. The shared-capture pair
# list is maintained by hand: a new pair of golden dirs that are one capture
# is not checked until it is added to golden_pairs.
#
# Prints one summary line in every mode:
#   - golden floor: <t> tests, <f> files, <r> rows, <e> capture-exempt
# and exits nonzero on any violation.

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
golden_root="$repo/MCNuX/test"
output_root=""
names=()

while [ $# -gt 0 ]; do
  case "$1" in
    --golden-root)
      [ $# -ge 2 ] || { echo "✗ golden floor: --golden-root needs a directory" >&2; exit 2; }
      golden_root="$2"; shift 2 ;;
    --output-root)
      [ $# -ge 2 ] || { echo "✗ golden floor: --output-root needs a directory" >&2; exit 2; }
      output_root="$2"; shift 2 ;;
    -*)
      echo "✗ golden floor: unknown option $1" >&2; exit 2 ;;
    *)
      names+=("$1"); shift ;;
  esac
done

if [ -z "$output_root" ]; then
  if [ -z "${CACTUSX:-}" ]; then
    echo "✗ missing required env var: CACTUSX (or pass --output-root)" >&2
    exit 1
  fi
  output_root="$CACTUSX/TEST/mcnux/MCNuX"
fi

capture="${MCNX_TEST_CAPTURE:-no}"

# Violations, one per line: "<test>: <cause>". Appended by the check
# functions, which run in this shell (never in a subshell or a pipeline, or
# the record and the counters are lost).
violations=()
ntests=0
nfiles=0
nrows=0
nexempt=0

violation() { # <test> <cause>
  violations+=("$1: $2")
}

# Relative paths of the *.tsv files under a directory, sorted, one per line
tsv_set() { # <dir>
  (cd "$1" && find . -type f -name '*.tsv' | sed 's|^\./||' | LC_ALL=C sort)
}

# Number of data rows: lines that are neither blank nor a comment, by the
# harness's own rule
data_rows() { # <file>
  grep -Evc '^[[:space:]]*(["#].*)?$' "$1"
}

# The file/row floor. Returns 0 when the test is clean (or capture-exempt).
check_file_row_floor() { # <name> <golden dir> <output dir>
  local name="$1" gdir="$2" odir="$3"
  local before=${#violations[@]}
  local gset oset f g o exempt=no

  if [ ! -d "$gdir" ]; then
    violation "$name" "golden dir missing: $gdir"
  fi
  if [ ! -d "$odir" ]; then
    violation "$name" "output dir missing: $odir"
  fi
  [ ${#violations[@]} -eq "$before" ] || return 1

  gset="$(tsv_set "$gdir")"
  oset="$(tsv_set "$odir")"

  if [ -z "$gset" ]; then
    if [ "$capture" = "yes" ]; then
      echo "- golden floor: $name is capture-exempt (empty golden dir, MCNX_TEST_CAPTURE=yes)"
      nexempt=$((nexempt + 1))
      exempt=yes
    else
      violation "$name" "golden dir holds no *.tsv, the harness pass is vacuous: $gdir (a deliberate capture step needs MCNX_TEST_CAPTURE=yes)"
    fi
  fi

  if [ "$exempt" = "no" ] && [ -n "$gset" ]; then
    while IFS= read -r f; do
      [ -n "$f" ] || continue
      if ! grep -Fxq -- "$f" <<< "$gset"; then
        violation "$name" "produced file has no golden: $f"
      fi
    done <<< "$oset"
    while IFS= read -r f; do
      [ -n "$f" ] || continue
      if ! grep -Fxq -- "$f" <<< "$oset"; then
        violation "$name" "golden file was not produced: $f"
        continue
      fi
      g=$(data_rows "$gdir/$f")
      o=$(data_rows "$odir/$f")
      nfiles=$((nfiles + 1))
      nrows=$((nrows + g))
      if [ "$g" -ne "$o" ]; then
        violation "$name" "row count differs in $f: golden $g rows, produced $o rows"
      fi
    done <<< "$gset"
  fi

  [ ${#violations[@]} -eq "$before" ]
}

# Column widths of a file as "<header> <rows>": the distinct TAB-separated
# field counts of its "#" header lines and of its data rows (same line
# classes as data_rows), each ascending and comma-joined, "-" when the file
# has no such line
column_widths() { # <file>
  awk -F'\t' '
    /^[[:space:]]*$/ || /^[[:space:]]*"/ { next }
    /^[[:space:]]*#/ { h[NF] = 1; next }
    { r[NF] = 1 }
    function join_widths(a,   max, k, i, s) {
      max = 0
      for (k in a) if (k + 0 > max) max = k + 0
      s = ""
      for (i = 1; i <= max; i++) if (i in a) s = s (s == "" ? "" : ",") i
      return s == "" ? "-" : s
    }
    END { print join_widths(h), join_widths(r) }
  ' "$1"
}

# The column floor: every golden *.tsv that was also produced must agree with
# its produced file in header field count and in the set of data-row field
# counts. Missing dirs, unpaired files and the capture-exempt empty golden dir
# are reported by check_file_row_floor and skipped here; nfiles and nrows are
# not touched. Returns 0 when the test is clean.
check_column_floor() { # <name> <golden dir> <output dir>
  local name="$1" gdir="$2" odir="$3"
  local before=${#violations[@]}
  local gset f g o gh gr oh or

  [ -d "$gdir" ] && [ -d "$odir" ] || return 0
  gset="$(tsv_set "$gdir")"

  while IFS= read -r f; do
    [ -n "$f" ] || continue
    [ -f "$odir/$f" ] || continue
    g=$(column_widths "$gdir/$f")
    o=$(column_widths "$odir/$f")
    [ "$g" = "$o" ] && continue
    gh="${g% *}"; gr="${g#* }"
    oh="${o% *}"; or="${o#* }"
    violation "$name" "column count differs in $f: golden header $gh / rows $gr fields, produced header $oh / rows $or fields"
  done <<< "$gset"

  [ ${#violations[@]} -eq "$before" ]
}

# Relative paths of the statistical tables under a directory (the *.tsv whose
# basename matches *stats*_diag*.tsv), sorted, one per line
stats_set() { # <dir>
  local f
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    case "${f##*/}" in
      *stats*_diag*.tsv) printf '%s\n' "$f" ;;
    esac
  done <<< "$(tsv_set "$1")"
}

# Z-score violations of one statistical table, one cause per line (nothing
# when the file is clean). Line classes as in column_widths. The last field of
# a data row is z; it is matched as text against a plain finite number before
# any numeric use, because awk's reading of "nan"/"inf" is not portable and
# "nan > 4" is false. The bound is inclusive, as stats_sigma_bound and
# zscore() in MCNuX/src/mcnux_stats.hxx (|estimate - expected| <= 4 sigma);
# this script cannot include that header, so the 4 is restated here.
zscore_causes() { # <file> <side: golden|produced> <relative path>
  awk -F'\t' -v side="$2" -v rel="$3" '
    BEGIN { bound = 4; nhead = 0; ndata = 0; tag = "[MCNX-VER-07] " side " " rel }
    /^[[:space:]]*$/ || /^[[:space:]]*"/ { next }
    /^[[:space:]]*#/ {
      nhead++
      if ($NF !~ /_z$/)
        print tag ": line " NR ": last header field \"" $NF "\" does not end in _z, the z column is not last"
      next
    }
    {
      ndata++
      z = $NF
      if (z !~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/) {
        print tag ": line " NR " (row i=" $3 "): z \"" z "\" is not a finite number"
        next
      }
      a = z + 0
      if (a < 0) a = -a
      if (a > bound)
        print tag ": line " NR " (row i=" $3 "): |z| > " bound ", z = " z
    }
    END {
      if (nhead == 0) print tag ": no header line, the z column cannot be identified"
      if (ndata == 0) print tag ": statistical table has no data row"
    }
  ' "$1"
}

# The z-score floor ([MCNX-VER-07], the |z| <= 4 clause of the
# statistical-reduction audit): every statistical table of the golden dir and
# of the produced dir is audited by zscore_causes, and a stats-* test whose
# golden dir holds *.tsv files must hold at least one statistical table.
# Missing dirs and the golden dir without any *.tsv stay with
# check_file_row_floor (so the capture exemption is untouched); nfiles and
# nrows are not touched. Returns 0 when the test is clean.
check_zscore_floor() { # <name> <golden dir> <output dir>
  local name="$1" gdir="$2" odir="$3"
  local before=${#violations[@]}
  local side dir sset f causes c

  for side in golden produced; do
    if [ "$side" = "golden" ]; then dir="$gdir"; else dir="$odir"; fi
    [ -d "$dir" ] || continue
    sset="$(stats_set "$dir")"
    if [ "$side" = "golden" ] && [ -z "$sset" ] && [ -n "$(tsv_set "$dir")" ]; then
      case "$name" in
        stats-*) violation "$name" "[MCNX-VER-07] golden dir of a stats-* test holds no statistical table (*stats*_diag*.tsv), the z-score audit is vacuous: $dir" ;;
      esac
    fi
    while IFS= read -r f; do
      [ -n "$f" ] || continue
      causes="$(zscore_causes "$dir/$f" "$side" "$f")"
      while IFS= read -r c; do
        [ -n "$c" ] || continue
        violation "$name" "$c"
      done <<< "$causes"
    done <<< "$sset"
  done

  [ ${#violations[@]} -eq "$before" ]
}

# Golden dirs that are one capture, as "<copy> <source> <mode> <ids>": the
# copy's golden dir is a verbatim copy of the source's, never a capture of the
# copy's own run. Mode "strict": equal *.tsv sets in both directions and every
# file byte-identical. Mode "common": only the *.tsv present in both dirs are
# byte-compared, a file-set difference is not a pair violation. <ids> is the
# spec id prefix of the cause text. Maintained by hand: a new shared-capture
# pair must be added here. trp-relabel-fixedseed is deliberately absent, its
# goldens are required to differ from the explicit leg.
golden_pairs=(
  "trp-alpha-limit-relabeled trp-alpha-limit-explicit strict [MCNX-VER-06] [MCNX-TRP-05]"
  "ghost-fold-driver-twobox ghost-fold-driver-onebox common [MCNX-VER-06]"
  "ghost-fold-emission-twobox ghost-fold-emission-onebox common [MCNX-VER-06]"
)

# Copies of the pairs already compared (space-delimited), so that a run that
# selects both members reports each difference once
pairs_done=" "

# The pair identity ([MCNX-VER-06], and [MCNX-TRP-05] for the alpha-limit
# pair): when <name> is a member of a golden_pairs entry, the two golden dirs
# $golden_root/<copy> and $golden_root/<source> must be the same capture.
# Golden against golden only: the output dir argument is never read (produced
# outputs agree with a golden at harness tolerance, not bitwise) and parfiles
# are not compared. The partner dir is read whether or not it is selected.
# Violations are recorded under the copy's name. A member's own golden dir
# that is missing or holds no *.tsv stays with check_file_row_floor (and its
# capture exemption); the partner's is a violation here unless the partner is
# itself selected or MCNX_TEST_CAPTURE=yes. nfiles and nrows are not touched.
# Returns 0 when the test is clean.
check_pair_identity() { # <name> <golden dir> <output dir, unused>
  local name="$1"
  local before=${#violations[@]}
  local entry copy source mode ids partner own_dir partner_dir cdir sdir
  local own_set partner_set cset sset f n selected remedy

  for entry in "${golden_pairs[@]}"; do
    read -r copy source mode ids <<< "$entry"
    if [ "$name" = "$copy" ]; then
      partner="$source"
    elif [ "$name" = "$source" ]; then
      partner="$copy"
    else
      continue
    fi
    case "$pairs_done" in
      *" $copy "*) continue ;;
    esac

    cdir="$golden_root/$copy"
    sdir="$golden_root/$source"
    own_dir="$golden_root/$name"
    partner_dir="$golden_root/$partner"
    remedy="copy the $source capture over, never recapture the copy"

    own_set=""
    [ -d "$own_dir" ] && own_set="$(tsv_set "$own_dir")"
    [ -n "$own_set" ] || continue

    partner_set=""
    [ -d "$partner_dir" ] && partner_set="$(tsv_set "$partner_dir")"
    if [ -z "$partner_set" ]; then
      selected=no
      for n in "${names[@]}"; do
        [ "$n" = "$partner" ] && selected=yes
      done
      if [ "$selected" = "no" ] && [ "$capture" != "yes" ]; then
        violation "$copy" "$ids golden dir cannot be shown to be the same capture as $source: golden dir of $partner is missing or holds no *.tsv: $partner_dir ($remedy)"
      fi
      continue
    fi

    pairs_done="$pairs_done$copy "
    if [ "$name" = "$copy" ]; then
      cset="$own_set"; sset="$partner_set"
    else
      cset="$partner_set"; sset="$own_set"
    fi

    while IFS= read -r f; do
      [ -n "$f" ] || continue
      if ! grep -Fxq -- "$f" <<< "$sset"; then
        [ "$mode" = "strict" ] && violation "$copy" "$ids golden dir is not the same capture as $source: $f exists only in $copy ($remedy)"
        continue
      fi
      if ! cmp -s "$cdir/$f" "$sdir/$f"; then
        violation "$copy" "$ids golden dir is not the same capture as $source: $f differs byte-wise ($remedy)"
      fi
    done <<< "$cset"
    if [ "$mode" = "strict" ]; then
      while IFS= read -r f; do
        [ -n "$f" ] || continue
        if ! grep -Fxq -- "$f" <<< "$cset"; then
          violation "$copy" "$ids golden dir is not the same capture as $source: $f exists only in $source ($remedy)"
        fi
      done <<< "$sset"
    fi
  done

  [ ${#violations[@]} -eq "$before" ]
}

# The per-test checks, each called as <check> <name> <golden dir> <output dir>
# and returning 0 on pass.
per_test_checks=(check_file_row_floor check_column_floor check_zscore_floor check_pair_identity)

if [ ! -d "$golden_root" ]; then
  echo "✗ golden floor: golden root missing: $golden_root" >&2
  exit 1
fi

# The tests: every <name>.par of the golden root, or the names given
if [ ${#names[@]} -eq 0 ]; then
  for p in "$golden_root"/*.par; do
    [ -f "$p" ] || continue
    n="${p##*/}"
    names+=("${n%.par}")
  done
  if [ ${#names[@]} -eq 0 ]; then
    echo "✗ golden floor: no parfiles found in $golden_root/" >&2
    exit 1
  fi
fi

for name in "${names[@]}"; do
  ntests=$((ntests + 1))
  if [ ! -f "$golden_root/$name.par" ]; then
    violation "$name" "no parfile $golden_root/$name.par"
    continue
  fi
  for check in "${per_test_checks[@]}"; do
    "$check" "$name" "$golden_root/$name" "$output_root/$name"
  done
done

echo "- golden floor: $ntests tests, $nfiles files, $nrows rows, $nexempt capture-exempt"

nv=${#violations[@]}
if [ "$nv" -gt 0 ]; then
  echo "✗ test: golden floor not met — $nv violation(s) ([MCNX-VER-01]; z-score causes cite [MCNX-VER-07], pair-identity causes [MCNX-VER-06])" >&2
  i=0
  for v in "${violations[@]}"; do
    [ "$i" -ge 20 ] && break
    echo "  $v" >&2
    i=$((i + 1))
  done
  [ "$nv" -gt 20 ] && echo "  ... and $((nv - 20)) more" >&2
  echo "  golden root: $golden_root, output root: $output_root" >&2
  exit 1
fi
exit 0
