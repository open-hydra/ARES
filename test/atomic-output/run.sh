#!/usr/bin/env bash
#===============================================================================
#  Outputs replaced only by complete files (atomic-output of [ARES-IO])
#
#  ./run.sh
#  ORION writes each field, wall and diagnostic output under a temporary name
#  (field.part.tec for field.tec, field.part.vtm for field.vtm) and renames it
#  over the old file: atomic-output = true (the default) syncs it first,
#  nosync does not, false writes in place. The coarse turbulent flat plate of
#  ../turbulence-smoke (Spalart-Allmaras, 40 x 32 cells, a wall) runs 5
#  steady iterations and writes the three outputs once, at its end, in
#  runs/<check>. A folder at the temporary name of an output makes it
#  unwritable:
#  - unwritable (Tecplot ASCII and vtk raw): after a first run, a second one
#    (7 iterations) with folders at the three temporary names prints for each
#    output " [WARNING] OUTPUT/<name>.<tec|vtm> was not written (status <n>): disk
#    full, quota or permission?", ends normally, and leaves the files of the
#    first run byte for byte, no file more (vtk: the .vtm and the block files
#    it lists; the block files of the new set are removed);
#  - nosync: the same run with atomic-output = nosync writes through the
#    temporary names too: the three warnings;
#  - in place (Tecplot ASCII and vtk raw): with atomic-output = false the run
#    writes the three outputs past the folders, no warning, the bytes of the
#    run with the default in an empty OUTPUT/;
#  - default of the program that runs ARES: ARES_atomic_default (hydra sets
#    it before the set-up) is the value of a run whose input.ini does not hold
#    atomic-output, and the key of input.ini wins over it (the driver
#    ../unit/atomic_default_check.f90, $ARES_ATOMIC_DEFAULT_BIN); a reading of
#    input.ini during the run (the driver again) keeps that value where the
#    file has no key, and takes the key of the file read again;
#  - leftovers at the start: the temporary files that a stopped run left in
#    OUTPUT/ (field, wall, diagnostic, every level and number, every format)
#    are removed at the start of a run, before its input is checked: a run
#    stopped by an error of input.ini removes them, and leaves the other files;
#  - leftovers at the end: temporary names that appear during a vtk run (made
#    by a mkdir put first on the PATH, which ARES calls before each vtk output)
#    are removed at the normal end of the run;
#  - refused value: atomic-output = yes stops the run at set-up with exit
#    status 1 and the message of the registry, and writes no output.
#  The binary is $ARES_BIN, or bin/ARES of the source tree.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"
BIN="${ARES_BIN:-$HERE/../../bin/ARES}"
DRIVER="${ARES_ATOMIC_DEFAULT_BIN:-$HERE/../../build/test/atomic_default_check}"
[[ -x "$BIN" ]] || { echo "no ARES binary at $BIN (set ARES_BIN)"; exit 1; }
SMOKE=$HERE/../turbulence-smoke

ulimit -s unlimited 2>/dev/null || true
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false

FAILS=0
fail() { echo "  [FAIL] $*"; FAILS=$((FAILS + 1)); }
ok()   { echo "  [ok  ] $*"; }

# prepare <dir>: an empty run folder with the inputs of the flat plate
prepare() {
  rm -rf "$1"; mkdir -p "$1/INPUT" "$1/OUTPUT"
  local f
  for f in phase.txt thermo.dat transport.dat; do ln -s "$SMOKE/tables/$f" "$1/INPUT/$f"; done
  (cd "$1" && python3 -B "$SMOKE/make_case.py" case SA) > /dev/null || fail "case generation ($1)"
}

# write_input <dir> <iterations> <sol-format> <extra [ARES-IO] line>
write_input() {
cat > "$1/input.ini" <<EOF
[ARES-Parameters]
iter-threshold = $2
newrun = .true.
res-threshold = 1e-300

[ARES-Physics]
equations = navier-stokes
turbulence = SA

[ARES-Numerics]
cfl = 0.4
vnn = 0.4
time-scheme = RK2
time-accurate = .false.
integration-variables = prim
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC

[ARES-IO]
sol-format = $3
sol-diter = 1000000000
shell-diter = 1000000000
$4

[ARES-Turbulence]
Prt = 0.9
EOF
}

# run <dir> <log>: the solver in <dir>; its exit status
run() { (cd "$1" && "$BIN" > "$2" 2>&1); }

# outputs <dir>: the output files of OUTPUT/ with their md5, the residual history (rewritten by every run) left out
outputs() { (cd "$1/OUTPUT" && find . -type f ! -name residual-history.dat | LC_ALL=C sort | xargs -r md5sum); }

# temporary <dir> <ext>: the temporary names of the three outputs of the extension ext
temporary() { echo "$1/OUTPUT/field.part.$2 $1/OUTPUT/wall.part.$2 $1/OUTPUT/diagnostic.part.$2"; }

WARNING_RE=' \[WARNING\] [^ ]+ was not written \(status [1-9][0-9]*\): disk full, quota or permission\?$'

# warnings <log> <expected count> [<extension>]: the warnings of a failed output; when there are three, one of each output,
# the whole line naming its file (OUTPUT/field.tec, OUTPUT/wall.tec, OUTPUT/diagnostic.tec for the extension tec)
warnings() {
  local n o
  n=$(grep -cE "$WARNING_RE" "$1")
  if [[ $n -ne $2 ]]; then echo "$n warnings in $1 (expected $2)"; return 1; fi
  if [[ $2 -eq 3 ]]; then
    for o in field wall diagnostic; do
      grep -qxE " \[WARNING\] OUTPUT/$o\.$3 was not written \(status [1-9][0-9]*\): disk full, quota or permission\?" "$1" \
        || { echo "no warning that names OUTPUT/$o.$3 in $1: $(grep -m1 'was not written' "$1")"; return 1; }
    done
  fi
  return 0
}

last_iteration() { awk 'NF > 0 && $1 ~ /^[0-9]+$/ {n = $1} END {print n + 0}' "$1/OUTPUT/residual-history.dat"; }

#-------------------------------------------------------------------------------
echo "-- unwritable output: warning, previous files kept --"
for fmt in "tecplot ascii" "vtk raw"; do
  ext=tec; [[ $fmt == vtk* ]] && ext=vtm
  d=runs/unwritable-${fmt// /-}; prepare "$d"
  write_input "$d" 5 "$fmt" ""
  run "$d" first.log; st=$?
  if [[ $st -ne 0 ]]; then fail "$fmt: first run exited $st"; tail -5 "$d/first.log"; continue; fi
  msg=$(warnings "$d/first.log" 0) || fail "$fmt, first run: $msg"
  outputs "$d" > "$d/before.md5"
  mkdir $(temporary "$d" $ext)
  write_input "$d" 7 "$fmt" ""
  run "$d" unwritable.log; st=$?
  if [[ $st -ne 0 ]]; then fail "$fmt: run with unwritable outputs exited $st"; tail -5 "$d/unwritable.log"; continue; fi
  if msg=$(warnings "$d/unwritable.log" 3 $ext); then ok "$fmt: three warnings, each naming OUTPUT/<output>.$ext"; else fail "$fmt: $msg"; fi
  last=$(last_iteration "$d")
  if [[ $last -eq 7 ]]; then ok "$fmt: the run went on to its end (iteration $last)"; else fail "$fmt: last iteration $last, not 7"; fi
  if outputs "$d" | cmp -s - "$d/before.md5"; then ok "$fmt: the files of the first run kept, byte for byte ($(wc -l < "$d/before.md5") files)"
  else fail "$fmt: the output files changed"; outputs "$d" | diff "$d/before.md5" - | head -10; fi
done

#-------------------------------------------------------------------------------
echo "-- nosync: written through the temporary names --"
d=runs/nosync; prepare "$d"; mkdir $(temporary "$d" tec)
write_input "$d" 5 "tecplot ascii" "atomic-output = nosync"
run "$d" run.log; st=$?
if [[ $st -ne 0 ]]; then fail "nosync: exited $st"; tail -5 "$d/run.log"
elif msg=$(warnings "$d/run.log" 3 tec); then ok "nosync: three warnings, each naming OUTPUT/<output>.tec"; else fail "nosync: $msg"; fi

#-------------------------------------------------------------------------------
echo "-- atomic-output = false: written in place --"
for fmt in "tecplot ascii" "vtk raw"; do
  ext=tec; [[ $fmt == vtk* ]] && ext=vtm
  r=runs/reference-${fmt// /-}; d=runs/in-place-${fmt// /-}
  prepare "$r"; write_input "$r" 5 "$fmt" ""
  run "$r" run.log; st=$?
  if [[ $st -ne 0 ]]; then fail "$fmt: reference run exited $st"; tail -5 "$r/run.log"; continue; fi
  outputs "$r" > "$r/reference.md5"
  prepare "$d"; mkdir $(temporary "$d" $ext); write_input "$d" 5 "$fmt" "atomic-output = false"
  run "$d" run.log; st=$?
  if [[ $st -ne 0 ]]; then fail "$fmt: run in place exited $st"; tail -5 "$d/run.log"; continue; fi
  if msg=$(warnings "$d/run.log" 0); then ok "$fmt: no warning"; else fail "$fmt: $msg"; fi
  if outputs "$d" | cmp -s - "$r/reference.md5"; then ok "$fmt: the bytes of the default, $(wc -l < "$r/reference.md5") files"
  else fail "$fmt: the outputs differ from those of the default"; outputs "$d" | diff "$r/reference.md5" - | head -10; fi
done

#-------------------------------------------------------------------------------
echo "-- the default of the program that runs ARES --"
if [[ ! -x "$DRIVER" ]]; then
  fail "no driver at $DRIVER (ARES_ATOMIC_DEFAULT_BIN)"
else
  d=runs/default; prepare "$d"
  check_default() {  # check_default <ARES_atomic_default> <[ARES-IO] line> <expected>
    write_input "$d" 5 "tecplot ascii" "$2"
    got=$(cd "$d" && "$DRIVER" "$1" 2>&1 | awk '$1 == "atomic-output" {print $2}')
    if [[ $got == "$3" ]]; then ok "default '$1', input '${2:-no key}': $got"
    else fail "default '$1', input '${2:-no key}': '$got', expected '$3'"; fi
  }
  check_default false  ""                       false
  check_default nosync ""                       nosync
  check_default false  "atomic-output = true"   true
  check_default true   "atomic-output = nosync" nosync
  check_reread() {  # check_reread <ARES_atomic_default> <[ARES-IO] line of the file read again> <expected>
    write_input "$d" 5 "tecplot ascii" "$2"; mv "$d/input.ini" "$d/second.ini"
    write_input "$d" 5 "tecplot ascii" ""
    out=$(cd "$d" && "$DRIVER" "$1" second.ini 2>&1)
    first=$(awk '$1 == "atomic-output" {print $2}' <<< "$out"); again=$(awk '$1 == "atomic-output-reread" {print $2}' <<< "$out")
    if [[ $first == "$1" && $again == "$3" ]]; then ok "default '$1', read again with '${2:-no key}': $again"
    else fail "default '$1', read again with '${2:-no key}': '$first' then '$again', expected '$1' then '$3'"; fi
  }
  check_reread nosync ""                      nosync
  check_reread nosync "atomic-output = false" false
fi

#-------------------------------------------------------------------------------
echo "-- leftovers removed at the start of a run --"
LEFT=(field.part.tec field.part.vtm field3.part.vtm field-level2.part.szplt field-prolongated.part.tec wall.part.tec
      wall-level2.part.vtm diagnostic.part.szplt diagnostic4.part.tec)
KEEP=(field.tec field.tec.part2 fieldnotes.txt other.part.tec vtk/fieldBlock1.vts)
d=runs/clean-start; prepare "$d"; mkdir -p "$d/OUTPUT/vtk"
for f in "${LEFT[@]}" "${KEEP[@]}"; do echo x > "$d/OUTPUT/$f"; done
# an error of input.ini, which stops the run at the check of its input
write_input "$d" 5 "tecplot ascii" "ini-error = maybe"
run "$d" run.log; st=$?
if [[ $st -eq 1 ]] && grep -q 'ini-error must be one of' "$d/run.log"; then ok "the run stopped at the check of its input"
else fail "the run did not stop at the check of its input (exit $st)"; tail -5 "$d/run.log"; fi
left=0; for f in "${LEFT[@]}"; do [[ -e $d/OUTPUT/$f ]] && { echo "  left: OUTPUT/$f"; left=$((left + 1)); }; done
if [[ $left -eq 0 ]]; then ok "${#LEFT[@]} temporary files removed"; else fail "$left of ${#LEFT[@]} temporary files left"; fi
kept=0; for f in "${KEEP[@]}"; do [[ -e $d/OUTPUT/$f ]] && kept=$((kept + 1)); done
if [[ $kept -eq ${#KEEP[@]} ]]; then ok "$kept other files kept"; else fail "$((${#KEEP[@]} - kept)) of the other files removed"; fi

#-------------------------------------------------------------------------------
echo "-- leftovers removed at the end of a run --"
REAL_MKDIR=$(command -v mkdir)
rm -rf runs/shim; "$REAL_MKDIR" -p runs/shim
cat > runs/shim/mkdir <<EOS
#!/bin/sh
"$REAL_MKDIR" "\$@" || exit \$?
touch OUTPUT/field9.part.vtm OUTPUT/wall9.part.tec OUTPUT/diagnostic9.part.vtm
echo called >> "$HERE/runs/shim/calls"
EOS
chmod +x runs/shim/mkdir
d=runs/clean-end; prepare "$d"; write_input "$d" 5 "vtk raw" ""
PATH="$HERE/runs/shim:$PATH" run "$d" run.log; st=$?
calls=$(cat runs/shim/calls 2>/dev/null | wc -l)
if [[ $st -ne 0 ]]; then fail "end: exited $st"; tail -5 "$d/run.log"
elif [[ $calls -lt 1 ]]; then fail "end: the mkdir of the PATH was not called"
else
  left=$(ls "$d"/OUTPUT/field9.part.vtm "$d"/OUTPUT/wall9.part.tec "$d"/OUTPUT/diagnostic9.part.vtm 2>/dev/null | wc -l)
  if [[ $left -eq 0 ]]; then ok "the 3 temporary files made during the run ($calls mkdir calls) removed at its end"
  else fail "$left of the 3 temporary files made during the run left at its end"; fi
fi

#-------------------------------------------------------------------------------
echo "-- a value that is not allowed --"
d=runs/refused; prepare "$d"; write_input "$d" 5 "tecplot ascii" "atomic-output = yes"
run "$d" run.log; st=$?
if [[ $st -eq 1 ]] && grep -q '\[ERROR\] atomic-output must be one of: true, nosync, false' "$d/run.log" \
   && [[ ! -e $d/OUTPUT/field.tec ]]; then
  ok "atomic-output = yes refused at set-up"
else
  fail "atomic-output = yes: exit $st, $(grep -c 'atomic-output must be one of' "$d/run.log") refusals, field.tec $( [[ -e $d/OUTPUT/field.tec ]] && echo written || echo absent)"
fi

if [[ $FAILS -gt 0 ]]; then echo "AtomicOutput: FAILED ($FAILS checks)"; exit 1; fi
echo "AtomicOutput: all checks passed"
