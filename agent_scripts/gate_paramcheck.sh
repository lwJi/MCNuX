#!/bin/bash

# Non-harness gate for MCNuX's startup aborts. The MCNuX_ParamCheck guards:
#   - specs/carpetx-thorn-integration.md [MCNX-CTX-06] ("Paramcheck guard
#     (exact)"): CarpetX::use_subcycling = yes;
#   - the packet-id collision ([MCNX-GPU-04]) of the synthetic packet seeder
#     with the emission loop;
#   - [MCNX-GPU-05]: a periodic domain (CarpetX::periodic = yes) with
#     transport active, since packets are not wrapped at periodic faces;
#   - [MCNX-PKT-02], [MCNX-HYD-05]: more than one refinement level allowed
#     (CarpetX::max_num_levels > 1) with emission, a depositing path or the
#     ledger closure on, since none of them masks cells covered by a finer
#     level; a two-level run that only free-streams synthetic packets must
#     still run;
# and the table load of MCNuX_LoadTables:
#   - [MCNX-GPU-08], [MCNX-OPA-08]: a missing or structurally malformed
#     weaklib table, and exactly one load per table in a valid run;
#   - [MCNX-GPU-09], [MCNX-OPA-01]: that run uploads the tables once, and in
#     every step the coefficients evaluated in packet kernels are bitwise equal
#     to the host evaluation and to the WeakLibInterp kernels;
#   - [MCNX-OPA-04]: there the scattering opacity also has the magnitude of an
#     independent neutral-current estimate.
# For each guard, the rejected parameter file must abort at CCTK_PARAMCHECK with
# that guard's own error, and the identical file with one parameter flipped
# must run. Interactions, emission and the relabeled scheme with the table source
# are not guarded, so they are checked by valid runs only: they consume the resident
# tables, scatter with a closing ledger ([MCNX-HYD-05]), never absorb or emit a
# nu_x, report their range clamps and repeat exactly
# ([MCNX-GPU-10], [MCNX-GPU-11], [MCNX-OPA-05]). Emission must also use
# the table's own energy grid, leave cells below the tabulated densities
# dark, and create both electron species in a hot, neutron-rich fluid
# ([MCNX-PKT-03], [MCNX-OPA-06], [MCNX-OPA-04]). The relabeled scheme must keep
# kappa_a' Dt_c <= xi in every cell ([MCNX-TRP-04]), and with alpha fixed to 1 it
# must reproduce the explicit run exactly ([MCNX-TRP-05]).
#
# One guard fires during evolution instead of at CCTK_PARAMCHECK: the per-step
# episode cap of the sampling-episode loop ([MCNX-INT-02]). A packet that
# reaches max_episodes_per_step with time left in its step must abort the run
# with an error naming the cap and the pass that advanced the packet (the
# episode driver, or the creation-step remainder of the emission loop); again
# the identical file with one parameter changed must run. These cases need no
# tables.
#
# So does the per-step packet motion bound ([MCNX-GPU-05] excursion bound, with
# [MCNX-HYD-02]): a packet for which a gather, a deposit or the end-of-step
# position would lie more than the ghost width beyond its starting box, inside
# the domain, must abort the run with an error naming the bound G_d in cells,
# the direction and the mover (the geodesic push, the episode driver, or the
# creation-step remainder). One pair per mover, on a two-box grid; the twins
# differ in the time step only. No tables needed either.
#
# The table-load, table-interaction, table-emission and table-relabeling cases
# need the production tables under $HOME/Datas/wl_tables (agent_scripts/sandbox/setup.sh), except for
# the missing-file abort; without them (CI) the rest is reported as skipped.
# The summary states how many cases (distinct gate parfiles) were run and how
# many were skipped. With MCNX_GATE_STRICT=yes a skipped case is a failure: the
# script names each skipped case on stderr and exits nonzero. The switch is off
# by default (any value other than "yes"), because CI has no tables and must
# still pass on the cases it can run; with the tables present it changes
# nothing.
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
strict="${MCNX_GATE_STRICT:-no}"

# The cases run so far: each gate parfile once, however often it is launched
# (check_repeatable runs its parfile twice). Blank-separated, blank at both
# ends. run_case must be called in this shell, never in a subshell or a
# pipeline, or the record is lost.
ran_cases=" "

run_case() { # <name>; leaves output in $outdir/<name>.log, returns exit status
  local name="$1"
  case "$ran_cases" in
    *" $name "*) ;;
    *) ran_cases="$ran_cases$name " ;;
  esac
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

# The same for a guard that fires during evolution: the run must abort with the
# expected MCNuX error, whether or not a transport step was logged first.
check_runtime_abort() { # <name> <expected message>
  local name="$1" message="$2" log="$outdir/$1.log" status
  run_case "$name"
  status=$?
  if [ "$status" -eq 0 ]; then
    echo "✗ $name: run completed (expected an abort during evolution)"
    return 1
  fi
  if ! grep -qF 'in thorn MCNuX' "$log" || ! grep -qF -- "$message" "$log"; then
    echo "✗ $name: aborted (status $status) but without the expected MCNuX error"
    grep -m 6 -A 3 '^ERROR from host' "$log"
    return 1
  fi
  echo "✓ $name: aborted during evolution with MCNuX's error (status $status)"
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

# A pair whose abort fires during evolution.
runtime_gate_case() { # <key> <abort name> <expected message> <ok name> [<evidence>...]
  local ok="$4"
  if ! check_twins "$1" "$2" "$4"; then
    rc=1
    return
  fi
  check_runtime_abort "$2" "$3" || rc=1
  shift 4
  check_run "$ok" "$@" || rc=1
}

# Reductions of a run's log, all over the whole run.
episode_lines() { # <name>; of the driver and of the creation-step remainder
  grep -e 'MCNuX episode driver:' -e 'MCNuX episode creation-step remainder:' \
    "$outdir/$1.log"
}

emission_lines() { # <name>; one per step, then one per packet (test_emission)
  grep -e 'MCNuX emission step [0-9]*: created' \
    -e 'MCNuX emission created packet' "$outdir/$1.log"
}

# Over all steps: the number of steps, packets created, nu_x among them, the
# number of energy bins (0 if it changes between steps), and the nu_e and nu_e_bar
# among the packets.
emission_totals() { # <name>
  sed -n 's/.*MCNuX emission step [0-9]*: created \([0-9]*\) packets (nu_e \([0-9]*\), nu_e_bar \([0-9]*\), nu_x \([0-9]*\)) on \([0-9]*\) energy bins.*/\1 \4 \5 \2 \3/p' \
    "$outdir/$1.log" |
    awk '{ if (NR > 1 && $3 != bins) mixed = 1
           steps++; packets += $1; nux += $2; bins = $3
           nue += $4; nuebar += $5 }
         END { print steps + 0, packets + 0, nux + 0, mixed ? 0 : bins + 0,
                     nue + 0, nuebar + 0 }'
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

# The table-mode scattering opacity must be large enough to matter, and the
# ledger must close over the scattered momentum: five channels on the initial
# leg and on each of the four steps. Gross momentum activity proves that the
# closure had something to check.
check_scattering_closes() { # <name>
  local name="$1" log="$outdir/$1.log" scatterings passed active
  scatterings=$(episode_total "$name" 'scattering events')
  if [ "$scatterings" -lt 1 ]; then
    echo "✗ $name: no scattering events"
    return 1
  fi
  passed=$(grep -c 'MCNuX ledger closure .* PASS$' "$log")
  active=$(sed -n 's/.*MCNuX ledger closure P_[xyz]: .*gross = \([^,]*\),.*/\1/p' "$log" |
    awk '$1 + 0 > 0 { n++ } END { print n + 0 }')
  if [ "$passed" -ne 25 ] || [ "$active" -lt 1 ]; then
    echo "✗ $name: $passed ledger channels closed, $active momentum channels active (expected 25 and at least 1)"
    return 1
  fi
  echo "✓ $name: $scatterings scattering events, ledger closed ($active active momentum channels)"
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

# The created packets of table_emission_ok and table_relabeled_ok, against the energy nodes logged when
# the tables were read and against the output tables. Numbers are printed with
# 17 digits, so equality here is equality of the doubles.
check_created_packets() { # <name>
  local name="$1" log="$outdir/$1.log" e_p result
  local creation="$outdir/$name/mcnux-mcnux_creation_diag.it000002.x.tsv"
  local emission="$outdir/$name/mcnux-mcnux_emission_diag.it000002.x.tsv"
  if [ ! -r "$creation" ] || [ ! -r "$emission" ]; then
    echo "✗ $name: missing $creation or $emission"
    return 1
  fi
  e_p=$(settings "$name" | sed -n 's/^MCNuX::E_p *= *//p')
  set -- $(emission_totals "$name")
  if [ "$1" -ne 2 ] || [ "$2" -lt 1 ] || [ "$3" -ne 0 ]; then
    echo "✗ $name: $1 emission steps with $2 packets, $3 of them nu_x (expected 2, at least 1 and 0)"
    return 1
  fi
  if ! result=$(awk -v e_p="$e_p" -v total="$2" -v bins="$4" '
      function fail(message) { print message; failed = 1; exit 1 }
      # Center, along one axis, of the cell of [-1, 1] / 8 that contains x.
      function center(x) { return -1 + 0.25 * (int((x + 1) / 0.25) + 0.5) }
      FNR == 1 { file++ }
      file == 1 && /MCNuX EmAb energy node [0-9]+:/ {
        sub(/.*energy node /, ""); sub(/:/, "")
        if ($1 + 0 != nodes) fail("energy nodes are not logged in order")
        E[nodes++] = $2 + 0
      }
      file == 1 && /MCNuX emission created packet [0-9]+:/ {
        sub(/.*created packet /, ""); gsub(/[:,]/, "")
        # <id> species <s> bin <b> nu <nu> MeV weight <w>
        packets++; id = $1 + 0; b = $5 + 0; nu = $7 + 0; w[id] = $10 + 0
        if ($3 + 0 != 0 && $3 + 0 != 1) fail("packet " id " has species " $3)
        if (b < 0 || b >= bins) fail("packet " id " is in bin " b)
        if (nu != 0.5 * (E[b] + E[b + 1]))
          fail("packet " id ": nu is not the center of bin " b)
        if (w[id] != e_p / nu) fail("packet " id ": weight is not E_p/nu")
      }
      file > 1 && /^#/ { next }
      file == 2 && ($3 + 1) in w { # $4 is the time left in the creation step
        created++
        x = center($5); y = center($6); z = center($7)
        if (x * x + y * y + z * z > 0.25)
          fail("packet " $3 + 1 " was created outside the sphere")
      }
      file == 2 && !(($3 + 1) in w) && $4 + 0 != 0 {
        fail("packet " $3 + 1 " is in the creation table but not in the log")
      }
      file == 3 && $4 + 0 != 0 {
        live++
        if ($4 + 0 != $3 + 1 || !(($3 + 1) in w) || $5 + 0 != w[$3 + 1])
          fail("live packet " $4 + 0 " does not have its logged weight")
      }
      END {
        if (failed) exit 1
        if (nodes != bins + 1) fail(nodes + 0 " energy nodes, " bins " bins")
        if (packets != total || created != total)
          fail(packets + 0 " packets logged and " created + 0 " in the creation table, " total " created")
        if (live < 1) fail("no live packet to compare weights with")
        print packets " packets at the centers of " bins " table bins, " live " still live"
      }' "$log" "$creation" "$emission"); then
    echo "✗ $name: $result"
    return 1
  fi
  echo "✓ $name: $result"
}

# Both electron species must be emitted, and together they must be all packets.
check_both_species() { # <name>
  local name="$1" steps packets nux bins nue nuebar
  read -r steps packets nux bins nue nuebar <<< "$(emission_totals "$name")"
  if [ "$steps" -ne 2 ] || [ "$nue" -lt 1 ] || [ "$nuebar" -lt 1 ] ||
     [ "$nux" -ne 0 ] || [ "$bins" -lt 1 ] ||
     [ "$((nue + nuebar))" -ne "$packets" ]; then
    echo "✗ $name: $steps emission steps, $nue nu_e, $nuebar nu_e_bar, $nux nu_x, $packets packets, $bins bins (expected 2, at least 1, at least 1, 0, the sum of the species, at least 1)"
    return 1
  fi
  echo "✓ $name: $nue nu_e and $nuebar nu_e_bar emitted, no nu_x"
}

# Two finished runs must have the same files and the same episode, emission and
# clamp lines.
same_output() { # <name> <other name>; file differences go to $outdir/<other>.diff
  diff -r "$outdir/$1" "$outdir/$2" > "$outdir/$2.diff" 2>&1 &&
    [ "$(episode_lines "$1")" = "$(episode_lines "$2")" ] &&
    [ "$(emission_lines "$1")" = "$(emission_lines "$2")" ] &&
    [ "$(clamp_lines "$1")" = "$(clamp_lines "$2")" ]
}

# Run the parfile a second time: its files and its episode, emission and clamp
# lines must not change. Keeps the first run as <name>.first{,.log}.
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
  if ! same_output "$first" "$name"; then
    echo "✗ $name: two runs differ (files: $outdir/$name.diff; logs: $first.log, $name.log)"
    return 1
  fi
  echo "✓ $name: two runs are identical"
}

# [MCNX-TRP-05]: the relabeled run with alpha fixed to 1 against the explicit run,
# both already made. The explicit run must have both event types, or the
# comparison would not test the event law.
check_alpha_one() { # <explicit name> <alpha = 1 name>
  local explicit="$1" one="$2" scatterings absorptions
  local keys='^[[:space:]]*\(MCNuX::trapped_scheme\|MCNuX::trp_alpha_fixed\|IO::out_dir\)[[:space:]]*='
  if [ "$(settings "$explicit" | grep -v "$keys")" \
       != "$(settings "$one" | grep -v "$keys")" ]; then
    echo "✗ $explicit / $one: gate parfiles differ in more than the scheme, the fixed alpha and the output directory"
    return 1
  fi
  if ! settings "$explicit" | grep -q '^MCNuX::trapped_scheme = "explicit"$' ||
     ! settings "$one" | grep -q '^MCNuX::trapped_scheme = "relabeled"$' ||
     ! settings "$one" | grep -q '^MCNuX::trp_alpha_fixed = 1\.0$'; then
    echo "✗ $explicit / $one: not an explicit run and a relabeled run with alpha = 1"
    return 1
  fi
  scatterings=$(episode_total "$explicit" 'scattering events')
  absorptions=$(episode_total "$explicit" 'absorption events')
  if [ "$scatterings" -lt 1 ] || [ "$absorptions" -lt 1 ]; then
    echo "✗ $explicit: $scatterings scattering and $absorptions absorption events (expected at least 1 of each)"
    return 1
  fi
  if ! ls "$outdir/$explicit"/*.tsv > /dev/null 2>&1; then
    echo "✗ $explicit: no TSV output to compare"
    return 1
  fi
  if ! same_output "$explicit" "$one"; then
    echo "✗ $one: differs from the explicit run (files: $outdir/$one.diff; logs: $explicit.log, $one.log)"
    return 1
  fi
  echo "✓ $one: identical to $explicit ($scatterings scattering, $absorptions absorption events)"
}

# [MCNX-TRP-04]: on the initial leg and in each of the two steps, no cell may
# exceed the parfile's xi or deviate from the selection rule, and the rule must
# have relabeled something (min alpha < 1).
check_alpha_bound() { # <name>
  local name="$1" xi result
  xi=$(settings "$name" | sed -n 's/^MCNuX::trp_xi *= *//p')
  if ! result=$(sed -n "s/.*MCNuX alpha selection: max kappa_a' Dt_c \([^ ]*\) (xi [^)]*), violating cells \([^,]*\), alpha-mismatch cells \([^,]*\), min alpha \(.*\)/\1 \2 \3 \4/p" \
         "$outdir/$name.log" |
       awk -v xi="$xi" '
         { lines++
           # Negated, so that a NaN fails.
           if (!($1 + 0 > 0 && $1 + 0 <= xi + 0) || $1 !~ /^[0-9]/ ||
               $2 != "0" || $3 != "0" || !($4 + 0 > 0 && $4 + 0 < 1))
             bad++
           last = "max kappa_a'\'' Dt_c " $1 ", min alpha " $4 }
         END { print lines + 0 " checks, " bad + 0 " failed; xi " xi ", " last
               exit !(lines == 3 && bad + 0 == 0) }'); then
    echo "✗ $name: alpha selection: $result (expected 3 checks, 0 failed)"
    return 1
  fi
  echo "✓ $name: alpha selection: $result"
}

# [MCNX-CTX-06] single-rate pin.
gate_case 'CarpetX::use_subcycling' \
  subcycling_yes 'MCNuX requires CarpetX::use_subcycling = no' \
  subcycling_no

# Fixture collision: the synthetic seeder's hard-coded packet ids against the
# ids of emitted packets.
gate_case 'MCNuX::enable_emission' \
  seeder_collision_abort 'MCNuX::enable_emission = yes is incompatible with MCNuX::test_synthetic_packets = yes' \
  seeder_collision_ok 'MCNuX transport step 2:' 'MCNuX seeded 8 synthetic packets'

# [MCNX-GPU-05] periodic domain with transport active. As a regular
# expression the key does not match the CarpetX::periodic_<d> parameters.
gate_case 'CarpetX::periodic' \
  periodic_transport_abort 'MCNuX transport requires a non-periodic domain, but this run sets CarpetX::periodic = yes' \
  periodic_transport_ok 'MCNuX transport step 2:' 'MCNuX seeded 8 synthetic packets'

# [MCNX-PKT-02], [MCNX-HYD-05] single-level requirement of the emitting and
# depositing paths. The emission pair differs in the level limit; both twins
# tag every cell for refinement, so the valid one must report one level. The
# other three switches are each flipped on in a copy of one two-level
# free-streaming run, which itself must run with two levels.
multilevel='MCNuX emission, deposition and ledger closure require a single refinement level'
gate_case 'CarpetX::max_num_levels' \
  multilevel_emission_abort "$multilevel" \
  multilevel_emission_ok 'MCNuX transport step 1: iteration 1,' 'max levels = 1' \
  'MCNuX emission step 0: created'
check_run multilevel_freestream_ok 'MCNuX transport step 2:' 'max levels = 2' || rc=1
for switch in 'interactions:MCNuX::enable_interactions' \
              'closure:MCNuX::test_ledger_closure' \
              'deposit:MCNuX::test_synthetic_deposit'; do
  abort_case "${switch#*:}" "multilevel_${switch%%:*}_abort" "$multilevel" \
    multilevel_freestream_ok
done
# The refusal names the level limit of the run.
for name in emission interactions closure deposit; do
  if ! grep -qF 'but this run sets CarpetX::max_num_levels = 2' \
       "$outdir/multilevel_${name}_abort.log" 2> /dev/null; then
    echo "✗ multilevel_${name}_abort: the error does not name CarpetX::max_num_levels = 2"
    rc=1
  fi
done

# [MCNX-INT-02] episode cap, once per pass that runs the sampling-episode
# loop. The key is a regular expression in check_twins, hence the escapes. The
# cap's value is not repeated here: the message names the constant.
runtime_gate_case 'MCNuX::kappa_s0\[0\]' \
  episode_cap_driver_abort 'MCNuX episode driver: 8 packets reached the per-step episode cap max_episodes_per_step = ' \
  episode_cap_driver_ok 'MCNuX transport step 1:' 'MCNuX episode driver:'
runtime_gate_case 'MCNuX::kappa_s0\[0\]' \
  episode_cap_remainder_abort 'packets reached the per-step episode cap max_episodes_per_step = ' \
  episode_cap_remainder_ok 'MCNuX transport step 1:' \
  'MCNuX episode creation-step remainder:' 'MCNuX emission step 0: created'
# The label of the pass is part of the remainder case's error (the number of
# capped packets before it is not pinned).
if ! grep -q 'MCNuX episode creation-step remainder: [0-9]* packets reached the per-step episode cap max_episodes_per_step = ' \
     "$outdir/episode_cap_remainder_abort.log" 2> /dev/null; then
  echo "✗ episode_cap_remainder_abort: the cap error does not come from the creation-step remainder"
  rc=1
fi

# [MCNX-GPU-05] excursion bound, once per mover. Two boxes meet at x = 0 and
# have one ghost cell; dtfac = 2.0 is a step of two cells, 0.5 of half a cell.
# The push case pins the count: all eight packets of the "box face" fixture
# start within 2^-12 of the face and move across it by more than 1.5 cells.
# The other two counts depend on the event draws and are not pinned.
runtime_gate_case 'CarpetX::dtfac' \
  excursion_bound_push_abort 'MCNuX geodesic push: 8 packet(s) exceeded the per-step excursion bound G_x = 1 cell(s) beyond the starting box' \
  excursion_bound_push_ok 'MCNuX transport step 1:' 'MCNuX seeded 8 synthetic packets'
runtime_gate_case 'CarpetX::dtfac' \
  excursion_bound_driver_abort 'packet(s) exceeded the per-step excursion bound G_x = 1 cell(s) beyond the starting box' \
  excursion_bound_driver_ok 'MCNuX transport step 1:' 'MCNuX episode driver:'
runtime_gate_case 'CarpetX::dtfac' \
  excursion_bound_remainder_abort 'packet(s) exceeded the per-step excursion bound G_x = 1 cell(s) beyond the starting box' \
  excursion_bound_remainder_ok 'MCNuX transport step 1:' \
  'MCNuX episode creation-step remainder:' 'MCNuX emission step 0: created'
# The mover is part of the error (the number of packets before it is not
# pinned for these two).
for mover in 'driver:episode driver' 'remainder:creation-step remainder'; do
  if ! grep -q "MCNuX ${mover#*:}: [0-9]* packet(s) exceeded the per-step excursion bound G_x = 1 cell(s) beyond the starting box" \
       "$outdir/excursion_bound_${mover%%:*}_abort.log" 2> /dev/null; then
    echo "✗ excursion_bound_${mover%%:*}_abort: the excursion error does not come from the ${mover#*:}"
    rc=1
  fi
done

# [MCNX-GPU-08] table load. The EOS table is loaded first, so its missing-file
# abort needs no tables. The malformed cases pass a real table of the wrong
# kind: valid HDF5, wrong structure.
skipped=""
# The cases that need the production tables: every parfile run in the
# tables-present arm below and nowhere else. Maintained by hand against that
# arm; the skip line, the skipped count and the strict-mode errors all derive
# from this list.
table_cases="table_load_emab_abort table_load_iso_abort table_load_ok
  table_interactions_ok table_interactions_clamp_ok table_emission_ok
  table_emission_nuebar_ok table_alpha_one_ok table_relabeled_ok
  table_emission_clamp_ok"
skipped_cases=""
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
       'MCNuX table residency parity at iteration 2: 8 packets, 18 points, 0 mismatches' \
       'MCNuX table kappa_s magnitude: all species agree with the free-nucleon estimate'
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
    check_scattering_closes "$smoke" || rc=1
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

  # [MCNX-GPU-10] emission with the table source. Zero clamps also prove the
  # density floor: the ambient cells are below the rho axis and in range on the
  # others.
  smoke=table_emission_ok
  rm -rf "${outdir:?}/$smoke"
  if check_run "$smoke" 'MCNuX transport step 2:' 'MCNuX emission step 1: created'; then
    for table in EOS EmAb Iso; do
      check_once "$smoke" "MCNuX loaded $table table:" || rc=1
    done
    check_once "$smoke" 'MCNuX uploaded baseline tables:' || rc=1
    check_created_packets "$smoke" || rc=1
    check_clamps "$smoke" 'E 0, rho 0, T 0, Ye 0' || rc=1
    check_repeatable "$smoke" || rc=1
  else
    rc=1
  fi

  # [MCNX-OPA-04], [MCNX-GPU-10] hot, neutron-rich fluid, which emits both
  # electron species.
  smoke=table_emission_nuebar_ok
  rm -rf "${outdir:?}/$smoke"
  if check_run "$smoke" 'MCNuX transport step 2:' 'MCNuX emission step 1: created'; then
    for table in EOS EmAb Iso; do
      check_once "$smoke" "MCNuX loaded $table table:" || rc=1
    done
    check_once "$smoke" 'MCNuX uploaded baseline tables:' || rc=1
    check_both_species "$smoke" || rc=1
    check_clamps "$smoke" 'E 0, rho 0, T 0, Ye 0' || rc=1
    check_repeatable "$smoke" || rc=1
  else
    rc=1
  fi

  # [MCNX-TRP-05] table_emission_ok through the relabeled branch with alpha = 1.
  one=table_alpha_one_ok
  rm -rf "${outdir:?}/$one"
  if check_run "$one" 'MCNuX transport step 2:' 'MCNuX emission step 1: created'; then
    check_alpha_one table_emission_ok "$one" || rc=1
  else
    rc=1
  fi

  # [MCNX-TRP-04], [MCNX-GPU-10] the relabeled scheme with the table source and
  # the alpha-selection rule.
  smoke=table_relabeled_ok
  rm -rf "${outdir:?}/$smoke"
  if check_run "$smoke" 'MCNuX transport step 2:' \
       'MCNuX emission step 1: created' 'MCNuX ledger closure'; then
    for table in EOS EmAb Iso; do
      check_once "$smoke" "MCNuX loaded $table table:" || rc=1
    done
    check_once "$smoke" 'MCNuX uploaded baseline tables:' || rc=1
    check_created_packets "$smoke" || rc=1
    check_clamps "$smoke" 'E 0, rho 0, T 0, Ye 0' || rc=1
    check_alpha_bound "$smoke" || rc=1
    if [ "$(episode_total "$smoke" 'episodes')" -lt 1 ]; then
      echo "✗ $smoke: no episodes in its log"
      rc=1
    fi
    if [ "$(emission_lines "$smoke")" = "$(emission_lines table_emission_ok)" ]; then
      echo "✗ $smoke: creates the same packets as the explicit run table_emission_ok"
      rc=1
    fi
    check_repeatable "$smoke" || rc=1
  else
    rc=1
  fi

  # [MCNX-GPU-11] with Ye above its axis everywhere, the count pass clamps once
  # per (cell, species, bin) and step, and every episode of the driver and of the
  # creation-step remainder once.
  clamped=table_emission_clamp_ok
  if check_run "$clamped" 'MCNuX transport step 2:'; then
    read -r steps packets nux bins _ <<< "$(emission_totals "$clamped")"
    episodes=$(episode_total "$clamped" 'episodes')
    if [ "$steps" -ne 2 ] || [ "$packets" -lt 100 ] || [ "$nux" -ne 0 ] ||
       [ "$bins" -lt 1 ] || [ "$episodes" -lt 1 ]; then
      echo "✗ $clamped: $steps emission steps, $packets packets, $nux nu_x, $bins bins, $episodes episodes (expected 2, at least 100, 0, at least 1, at least 1)"
      rc=1
    else
      echo "✓ $clamped: $packets packets emitted, no nu_x"
    fi
    check_clamps "$clamped" \
      "E 0, rho 0, T 0, Ye $((512 * 3 * bins * steps + episodes))" || rc=1
  else
    rc=1
  fi
else
  skipped="; valid and malformed table loads, residency parity, table interactions, table emission and table relabeling skipped (no tables)"
  skipped_cases="$table_cases"
  names=$(printf '%s, ' $skipped_cases)
  echo "- ${names%, }: skipped (no tables in $tables)"
fi

# Strict mode: a skipped case fails the gate. Kept apart from the failures of
# the cases that ran, whose logs explain nothing about a skip.
n_run=$(set -- $ran_cases; echo $#)
n_skipped=$(set -- $skipped_cases; echo $#)
case_failed="$rc"
strict_failed=0
if [ "$strict" = yes ] && [ "$n_skipped" -gt 0 ]; then
  for name in $skipped_cases; do
    echo "✗ $name: skipped (no tables in $tables) with MCNX_GATE_STRICT=yes" >&2
  done
  strict_failed=1
  rc=1
fi

echo "- gate cases: $n_run run, $n_skipped skipped"
if [ "$case_failed" -ne 0 ]; then
  echo "✗ gate paramcheck failed — logs: $outdir/<parfile name>.log" >&2
fi
if [ "$strict_failed" -ne 0 ]; then
  echo "✗ gate paramcheck failed — MCNX_GATE_STRICT=yes and $n_skipped cases skipped: the production tables must be under \$HOME/Datas/wl_tables (agent_scripts/sandbox/setup.sh)" >&2
fi
if [ "$rc" -eq 0 ]; then
  echo "✓ gate paramcheck (MCNX-CTX-06, MCNX-INT-02, MCNX-GPU-05, MCNX-PKT-02, MCNX-HYD-05, MCNX-GPU-10, fixture collision, MCNX-GPU-08, MCNX-GPU-09, MCNX-GPU-11, MCNX-OPA-04, MCNX-PKT-03, MCNX-TRP-04, MCNX-TRP-05$skipped)"
fi
exit "$rc"
