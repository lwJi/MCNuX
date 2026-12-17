#!/bin/bash

# Non-harness gate for MCNuX's startup aborts. The MCNuX_ParamCheck guards:
#   - specs/carpetx-thorn-integration.md [MCNX-CTX-06] ("Paramcheck guard
#     (exact)"): CarpetX::use_subcycling = yes;
#   - specs/particle-container-and-gpu.md [MCNX-GPU-10]: the table coefficient
#     source combined with emission, interactions or the relabeled scheme;
#   - the packet-id collision ([MCNX-GPU-04]) of the synthetic packet seeder
#     with the emission loop;
# and the table load of MCNuX_LoadTables:
#   - [MCNX-GPU-08], [MCNX-OPA-08]: a missing or structurally malformed
#     weaklib table, and exactly one load per table in a valid run;
#   - [MCNX-GPU-09], [MCNX-OPA-01]: that run uploads the tables once, and in
#     every step the coefficients evaluated in packet kernels are bitwise equal
#     to the host evaluation and to the WeakLibInterp kernels.
# For each, the rejected parameter file must abort at CCTK_PARAMCHECK with
# that guard's own error, and the identical file with one parameter flipped
# must run. The table-load cases need the production tables under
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

# [MCNX-CTX-06] single-rate pin.
gate_case 'CarpetX::use_subcycling' \
  subcycling_yes 'MCNuX requires CarpetX::use_subcycling = no' \
  subcycling_no

# [MCNX-GPU-10] table-mode guards. These cases assert today's state: the
# relaxation criteria (a)-(d) are unmet, so every table combination must
# abort. Once one consumer meets them, its guard must be relaxed and its case
# here becomes a table-mode smoke run; the cases are separate entries so that
# each can flip on its own.
gate_case 'MCNuX::opacity_source' \
  table_emission_abort 'MCNuX::enable_emission = yes requires MCNuX::opacity_source = "analytic": no table-residency layer exists yet' \
  table_emission_ok 'MCNuX transport step 2:' 'MCNuX emission step 1: created'
gate_case 'MCNuX::opacity_source' \
  table_interactions_abort 'MCNuX::enable_interactions = yes requires MCNuX::opacity_source = "analytic": no table-residency layer exists yet' \
  table_interactions_ok 'MCNuX transport step 2:' 'MCNuX episode driver:'
gate_case 'MCNuX::opacity_source' \
  table_relabeled_abort 'MCNuX::trapped_scheme = "relabeled" requires MCNuX::opacity_source = "analytic": no table-residency layer exists yet' \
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
else
  skipped="; valid and malformed table loads and residency parity skipped (no tables)"
  echo "- table_load_emab_abort, table_load_iso_abort, table_load_ok: skipped (no tables in $tables)"
fi

if [ "$rc" -eq 0 ]; then
  echo "✓ gate paramcheck (MCNX-CTX-06, MCNX-GPU-10, fixture collision, MCNX-GPU-08, MCNX-GPU-09$skipped)"
else
  echo "✗ gate paramcheck failed — logs: $outdir/<parfile name>.log" >&2
fi
exit "$rc"
