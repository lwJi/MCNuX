#!/bin/bash

# Non-harness gate for MCNuX's startup aborts. The MCNuX_ParamCheck guards:
#   - specs/carpetx-thorn-integration.md [MCNX-CTX-06] ("Paramcheck guard
#     (exact)"): CarpetX::use_subcycling = yes;
#   - specs/particle-container-and-gpu.md [MCNX-GPU-10]: the table coefficient
#     source combined with emission or the relabeled scheme;
#   - the packet-id collision ([MCNX-GPU-04]) of the synthetic packet seeder
#     with the emission loop;
# and the table load of MCNuX_LoadTables:
#   - [MCNX-GPU-08], [MCNX-OPA-08]: a missing or structurally malformed
#     weaklib table, and exactly one load per table in a valid run;
#   - [MCNX-GPU-09], [MCNX-OPA-01]: that run uploads the tables once, and in
#     every step the coefficients evaluated in packet kernels are bitwise equal
#     to the host evaluation and to the WeakLibInterp kernels.
# For each guard, the rejected parameter file must abort at CCTK_PARAMCHECK with
# that guard's own error, and the identical file with one parameter flipped
# must run. Interactions with the table source are no longer guarded, so they are
# checked by valid runs only: they consume the resident tables, never absorb a
# nu_x, report their range clamps and repeat exactly ([MCNX-GPU-10],
# [MCNX-GPU-11], [MCNX-OPA-05]).
#
# The table-load and table-interaction cases need the production tables under
# $HOME/Datas/wl_tables (agent_scripts/sandbox/setup.sh), except for the
# missing-file abort; without them (CI) the rest is reported as skipped.
#
# This cannot be a Cactus regression test (specs/verification-suite-design.md:
# a deliberately-aborting run would be scored as a failure by the harness), so
# it drives the built executable directly. Run it after ./agent_scripts/build.sh,
# inside the sandbox. All transient output goes to $CACTUSX, never the repo;
# each run logs to $CACTUSX/GATE/mcnux/<parfile name>.log.

set -u

if [ -z "${CACTUSX:-}" ]; then
  echo "✗ missing required env var: CACTUSX" >&2
  exit 1
fi

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
gates="$repo/agent_scripts/gates"
exe="$CACTUSX/exe/cactus_mcnux"
outdir="$CACTUSX/GATE/mcnux"

if [ ! -x "$exe" ]; then
  echo "✗ missing executable: $exe (run ./agent_scripts/build.sh first)" >&2
  exit 1
fi

mkdir -p "$outdir"
rc=0

run_case() { # <name>; leaves output in $outdir/<name>.log, returns exit status
  local name="$1"
  ( cd "$CACTUSX" && "$exe" "$gates/$name.par" ) > "$outdir/$name.log" 2>&1
}

settings() { # <name>; the parfile without comment lines and blank lines
  grep -v '^[[:space:]]*\(#\|$\)' "$gates/$1.par"
}

# The two parfiles of a pair are the same run except for the switch under
# test; drift between them would invalidate the "identical file" clause.
check_twins() { # <key> <abort name> <ok name>
  local key="$1" abort="$2" ok="$3" name
  local key_line="^[[:space:]]*$key[[:space:]]*="
  for name in "$abort" "$ok"; do
    if [ ! -r "$gates/$name.par" ]; then
      echo "✗ $name: missing gate parfile"
      return 1
    fi
    if [ "$(settings "$name" | grep -c "$key_line")" -ne 1 ]; then
      echo "✗ $name: expected exactly one $key line"
      return 1
    fi
  done
  if [ "$(settings "$abort" | grep "$key_line")" \
       = "$(settings "$ok" | grep "$key_line")" ]; then
    echo "✗ $abort / $ok: $key does not differ"
    return 1
  fi
  if [ "$(settings "$abort" | grep -v "$key_line")" \
       != "$(settings "$ok" | grep -v "$key_line")" ]; then
    echo "✗ $abort / $ok: gate parfiles differ in more than $key"
    return 1
  fi
}

# The run must abort, the abort must be the expected MCNuX guard (a nonzero
# status from some other paramcheck routine, or from another MCNuX guard,
# would not prove this one fired), and it must precede any evolution.
check_abort() { # <name> <expected message>
  local name="$1" message="$2" log="$outdir/$1.log" status
  run_case "$name"
  status=$?
  if [ "$status" -eq 0 ]; then
    echo "✗ $name: run completed (expected a paramcheck abort)"
    return 1
  fi
  if ! grep -qF 'in thorn MCNuX' "$log" || ! grep -qF -- "$message" "$log"; then
    echo "✗ $name: aborted (status $status) but without the expected MCNuX error"
    grep -m 6 -A 3 '^ERROR from host' "$log"
    return 1
  fi
  # The number matters: the schedule listing, printed before CCTK_PARAMCHECK,
  # also contains "MCNuX transport step".
  if grep -q 'MCNuX transport step [0-9]' "$log"; then
    echo "✗ $name: aborted (status $status) only after evolution started"
    return 1
  fi
  echo "✓ $name: aborted at paramcheck with MCNuX's error (status $status)"
}

# The valid twin must run to completion with the guard scheduled, and its log
# must show the code path that the guard protects.
check_run() { # <name> [<run evidence>...]
  local name="$1" log="$outdir/$1.log" status evidence
  shift
  run_case "$name"
  status=$?
  if [ "$status" -ne 0 ]; then
    echo "✗ $name: run failed (status $status)"
    tail -20 "$log"
    return 1
  fi
  if ! grep -qF 'MCNuX_ParamCheck' "$log"; then
    echo "✗ $name: run completed but MCNuX_ParamCheck was not scheduled"
    return 1
  fi
  for evidence in "$@"; do
    if ! grep -qF -- "$evidence" "$log"; then
      echo "✗ $name: run completed without \"$evidence\" in its log"
      return 1
    fi
  done
  echo "✓ $name: ran to completion with the guard scheduled"
}

# For a valid run already made by check_run: the text must appear on exactly
# one log line (check_run's evidence only proves that it appears).
check_once() { # <name> <text>
  local name="$1" text="$2" count
  count=$(grep -cF -- "$text" "$outdir/$name.log")
  if [ "$count" -ne 1 ]; then
    echo "✗ $name: \"$text\" appears on $count log lines (expected 1)"
    return 1
  fi
  echo "✓ $name: exactly one \"$text\""
}

# The abort half of a pair, on its own where several abort parfiles share one
# valid twin. Returns nonzero only if the pair itself is invalid.
abort_case() { # <key> <abort name> <expected message> <ok name>
  if ! check_twins "$1" "$2" "$4"; then
    rc=1
    return 1
  fi
  check_abort "$2" "$3" || rc=1
}

gate_case() { # <key> <abort name> <expected message> <ok name> [<evidence>...]
  local ok="$4"
  abort_case "$1" "$2" "$3" "$4" || return
  shift 4
  check_run "$ok" "$@" || rc=1
}

# Reductions of a run's log, all over the whole run.
episode_lines() { # <name>
  grep -F 'MCNuX episode driver:' "$outdir/$1.log"
}

clamp_lines() { # <name>; the initial leg prints a zero line before any step
  grep -F 'MCNuX table clamps since the start of the run:' "$outdir/$1.log"
}

episode_total() { # <name> <quantity, as worded in the episode lines>
  episode_lines "$1" |
    sed -n "s/.*[ ,]\([0-9][0-9]*\) $2,.*/\1/p" |
    awk '{ n += $1 } END { print n + 0 }'
}

# The final clamp totals, against the expected "E <n>, rho <n>, T <n>, Ye <n>".
check_clamps() { # <name> <expected totals>
  local name="$1" expected="$2" totals
  totals=$(clamp_lines "$name" | tail -1 | sed 's/.*start of the run: //')
  if [ "$totals" != "$expected" ]; then
    echo "✗ $name: final table clamps are \"$totals\" (expected \"$expected\")"
    return 1
  fi
  echo "✓ $name: final table clamps are $totals"
}

# Who was absorbed, from the final packet table. The row of an absorbed packet
# is all zero; a live packet has pk_pt != 0 (column 10). Rows 2, 5 and 7
# (column 3) are the nu_x of the "table" fixture in MCNuX/src/mcnux_geodesic.cxx.
check_absorbed_species() { # <name>
  local name="$1" counts
  local table="$outdir/$name/mcnux-mcnux_packet_diag.it000004.x.tsv"
  if [ ! -r "$table" ]; then
    echo "✗ $name: missing packet table $table"
    return 1
  fi
  counts=$(awk '!/^#/ && NF >= 10 {
      nux = ($3 == 2 || $3 == 5 || $3 == 7)
      rows++
      if ($10 + 0 == 0) { if (nux) x++; else e++ }
    } END { print rows + 0, x + 0, e + 0 }' "$table")
  set -- $counts
  if [ "$1" -ne 8 ] || [ "$2" -ne 0 ] || [ "$3" -lt 1 ]; then
    echo "✗ $name: $1 packet rows, $2 nu_x and $3 electron-type packets absorbed (expected 8, 0 and at least 1)"
    return 1
  fi
  if [ "$(episode_total "$name" 'absorption events')" -ne "$3" ]; then
    echo "✗ $name: the logged absorption events do not match the $3 absorbed packets"
    return 1
  fi
  echo "✓ $name: $3 electron-type packets absorbed, no nu_x"
}

# Run the parfile a second time: its files, episode counts and clamp counts must
# not change. Keeps the first run as <name>.first{,.log}.
check_repeatable() { # <name>
  local name="$1" first="$1.first"
  rm -rf "${outdir:?}/$first"
  if ! ls "$outdir/$name"/*.tsv > /dev/null 2>&1; then
    echo "✗ $name: no TSV output to compare"
    return 1
  fi
  mv "$outdir/$name" "$outdir/$first"
  mv "$outdir/$name.log" "$outdir/$first.log"
  if ! run_case "$name"; then
    echo "✗ $name: second run failed"
    tail -20 "$outdir/$name.log"
    return 1
  fi
  if ! diff -r "$outdir/$first" "$outdir/$name" > "$outdir/$name.diff" 2>&1 ||
     [ "$(episode_lines "$first")" != "$(episode_lines "$name")" ] ||
     [ "$(clamp_lines "$first")" != "$(clamp_lines "$name")" ]; then
    echo "✗ $name: two runs differ (files: $outdir/$name.diff; logs: $first.log, $name.log)"
    return 1
  fi
  echo "✓ $name: two runs are identical"
}

# [MCNX-CTX-06] single-rate pin.
gate_case 'CarpetX::use_subcycling' \
  subcycling_yes 'MCNuX requires CarpetX::use_subcycling = no' \
  subcycling_no

# [MCNX-GPU-10] table-mode guards of the combinations that do not meet the
# relaxation criteria (a)-(d) yet. Once one does, its guard must be relaxed and
# its case here becomes a table-mode run, as for interactions below.
gate_case 'MCNuX::opacity_source' \
  table_emission_abort 'MCNuX::enable_emission = yes requires MCNuX::opacity_source = "analytic": the emission loop does not evaluate the resident weaklib tables yet' \
  table_emission_ok 'MCNuX transport step 2:' 'MCNuX emission step 1: created'
gate_case 'MCNuX::opacity_source' \
  table_relabeled_abort 'MCNuX::trapped_scheme = "relabeled" requires MCNuX::opacity_source = "analytic": the relabeling must act on emission and event sampling together' \
  table_relabeled_ok 'MCNuX transport step 2:'

# Fixture collision: the synthetic seeder's hard-coded packet ids against the
# ids of emitted packets.
gate_case 'MCNuX::enable_emission' \
  seeder_collision_abort 'MCNuX::enable_emission = yes is incompatible with MCNuX::test_synthetic_packets = yes' \
  seeder_collision_ok 'MCNuX transport step 2:' 'MCNuX seeded 8 synthetic packets'

# [MCNX-GPU-08] table load. The EOS table is loaded first, so its missing-file
# abort needs no tables. The malformed cases pass a real table of the wrong
# kind: valid HDF5, wrong structure.
skipped=""
abort_case 'MCNuX::eos_table_path' \
  table_load_missing_abort 'MCNuX cannot load the EOS table: file is missing or unreadable (MCNuX::eos_table_path = ' \
  table_load_ok
tables="$HOME/Datas/wl_tables/use_for_production"
if [ -r "$tables/wl-EOS-SFHo-15-25-50.h5" ] &&
   [ -r "$tables/wl-Op-SFHo-15-25-50-E40-EmAb.h5" ] &&
   [ -r "$tables/wl-Op-SFHo-15-25-50-E40-Iso.h5" ]; then
  abort_case 'MCNuX::emab_table_path' \
    table_load_emab_abort 'MCNuX cannot load the EmAb table: file is not a structurally valid weaklib table of this kind (MCNuX::emab_table_path = ' \
    table_load_ok
  abort_case 'MCNuX::iso_table_path' \
    table_load_iso_abort 'MCNuX cannot load the Iso table: file is not a structurally valid weaklib table of this kind (MCNuX::iso_table_path = ' \
    table_load_ok
  if check_run table_load_ok 'MCNuX transport step 2:' \
       'MCNuX loaded EOS table: load count 1, file opens 1,' \
       'MCNuX loaded EmAb table: load count 1, file opens 1, species count 2,' \
       'MCNuX loaded Iso table: load count 1, file opens 1, species count 2,' \
       'MCNuX uploaded baseline tables: upload count 1,' \
       'MCNuX table residency parity at iteration 2: 8 packets, 18 points, 0 mismatches'
  then
    for table in EOS EmAb Iso; do
      check_once table_load_ok "MCNuX loaded $table table:" || rc=1
    done
    check_once table_load_ok 'MCNuX uploaded baseline tables:' || rc=1
  else
    rc=1
  fi

  # [MCNX-GPU-10] interactions with the table source. A non-finite coefficient
  # aborts the run (fold_episode_audit).
  smoke=table_interactions_ok
  rm -rf "${outdir:?}/$smoke"
  if check_run "$smoke" 'MCNuX transport step 4:' 'MCNuX episode driver:'; then
    for table in EOS EmAb Iso; do
      check_once "$smoke" "MCNuX loaded $table table:" || rc=1
    done
    check_once "$smoke" 'MCNuX uploaded baseline tables:' || rc=1
    check_absorbed_species "$smoke" || rc=1
    check_clamps "$smoke" 'E 0, rho 0, T 0, Ye 0' || rc=1
    check_repeatable "$smoke" || rc=1
  else
    rc=1
  fi

  # [MCNX-GPU-11] every episode evaluates the tables once, here far above the
  # energy axis, so a lost count or a missing fold breaks the equality.
  clamped=table_interactions_clamp_ok
  if check_run "$clamped" 'MCNuX transport step 4:'; then
    episodes=$(episode_total "$clamped" 'episodes')
    if [ "$episodes" -lt 1 ]; then
      echo "✗ $clamped: no episodes in its log"
      rc=1
    fi
    check_clamps "$clamped" "E $episodes, rho 0, T 0, Ye 0" || rc=1
  else
    rc=1
  fi
else
  skipped="; valid and malformed table loads, residency parity and table interactions skipped (no tables)"
  echo "- table_load_emab_abort, table_load_iso_abort, table_load_ok, table_interactions_ok, table_interactions_clamp_ok: skipped (no tables in $tables)"
fi

if [ "$rc" -eq 0 ]; then
  echo "✓ gate paramcheck (MCNX-CTX-06, MCNX-GPU-10, fixture collision, MCNX-GPU-08, MCNX-GPU-09, MCNX-GPU-11$skipped)"
else
  echo "✗ gate paramcheck failed — logs: $outdir/<parfile name>.log" >&2
fi
exit "$rc"
