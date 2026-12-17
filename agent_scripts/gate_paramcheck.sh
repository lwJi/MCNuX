#!/bin/bash

# Non-harness gate for the MCNuX_ParamCheck startup guards:
#   - specs/carpetx-thorn-integration.md [MCNX-CTX-06] ("Paramcheck guard
#     (exact)"): CarpetX::use_subcycling = yes;
#   - specs/particle-container-and-gpu.md [MCNX-GPU-10]: the table coefficient
#     source combined with emission, interactions or the relabeled scheme;
#   - the packet-id collision ([MCNX-GPU-04]) of the synthetic packet seeder
#     with the emission loop.
# For each, the rejected parameter file must abort at CCTK_PARAMCHECK with
# that guard's own error, and the identical file with one parameter flipped
# must run.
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

gate_case() { # <key> <abort name> <expected message> <ok name> [<evidence>...]
  local key="$1" abort="$2" message="$3" ok="$4"
  shift 4
  if ! check_twins "$key" "$abort" "$ok"; then
    rc=1
    return
  fi
  check_abort "$abort" "$message" || rc=1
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

if [ "$rc" -eq 0 ]; then
  echo "✓ gate paramcheck (MCNX-CTX-06, MCNX-GPU-10, fixture collision)"
else
  echo "✗ gate paramcheck failed — logs: $outdir/<parfile name>.log" >&2
fi
exit "$rc"
