#!/usr/bin/env bash
#===============================================================================
#  Cut-overlap boundary codes
#
#  The boundary codes 105 and 106 (cut-overlap) are not read by this version
#  of ARES. A bc.txt that holds one must stop the run at set-up with a
#  non-zero exit code, the message
#    [ERROR] ARES: boundary code 105/106 (cut-overlap) is not supported by this version
#  and no solution, not with the message of a type ARES does not have. The
#  CO2 shock tube of real-fluid-shock-tube with 20 cells, the record of face
#  1 written with the code and the lines of a chimera record (the counts of
#  the donors of ghost rows 1 and 2, one donor line each):
#    1. code 105            -> refused at set-up;
#    2. code 106            -> refused at set-up;
#    3. the tube as it is   -> runs (control).
#  The binary is $ARES_BIN, or bin/ARES of the source tree.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"
BIN="${ARES_BIN:-$HERE/../../bin/ARES}"
[[ -x "$BIN" ]] || { echo "no ARES binary at $BIN (set ARES_BIN)"; exit 1; }
TUBE=../../../real-fluid-shock-tube
TEXT='[ERROR] ARES: boundary code 105/106 (cut-overlap) is not supported by this version'

ulimit -s unlimited 2>/dev/null || true
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false

fail=0
check() {
  if [[ $1 -eq 0 ]]; then echo "  [ok  ] $2"; else echo "  [FAIL] $2"; fail=1; fi
}

# run_case <tag> <code>: the tube in runs/<tag>, the record of face 1 written with <code> (300: as it is); exit code in
# runs/<tag>/rc
run_case() {
  local tag=$1 code=$2 dir=runs/$1
  rm -rf "$dir"
  mkdir -p "$dir/INPUT" "$dir/OUTPUT"
  for f in phase.txt thermo.dat transport.dat; do ln -s "../$TUBE/tables/$f" "$dir/INPUT/$f"; done
  (cd "$dir" && python3 -B "$TUBE/make_case.py" case 20 > /dev/null) || exit 1
  if [[ $code != 300 ]]; then
    awk -v c="$code" 'NR == 1 {
                        printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, c
                        printf "%8d%8d\n", 1, 1
                        printf "%8d%8d%8d%8d%24.16E\n", 1, 1, 1, 1, 1.0
                        printf "%8d%8d%8d%8d%24.16E\n", 1, 2, 1, 1, 1.0
                        next }
                      { print }' "$dir/INPUT/bc.txt" > "$dir/INPUT/bc.new" && mv "$dir/INPUT/bc.new" "$dir/INPUT/bc.txt"
  fi
  cat > "$dir/input.ini" <<EOF
[ARES-Parameters]
newrun = .true.
iter-threshold = 2

[ARES-Physics]
equations = euler

[ARES-Numerics]
cfl = 0.8
time-scheme = RK3
time-accurate = .true.
integration-variables = prim
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC
EOF
  (cd "$dir" && "$BIN" > log 2>&1; echo $? > rc)
}

# refused <tag>: a non-zero exit code, the message, no solution written
refused() {
  local d=runs/$1
  [[ "$(< "$d/rc")" -ne 0 && ! -f "$d/OUTPUT/field.tec" ]] && grep -a -q -F -- "$TEXT" "$d/log"
}
# ran <tag>: exit code 0, a solution written and no [ERROR] printed
ran() {
  local d=runs/$1
  [[ "$(< "$d/rc")" -eq 0 && -f "$d/OUTPUT/field.tec" ]] && ! grep -a -q -F '[ERROR]' "$d/log"
}
# said <tag>: the first error line of a log, under a failed check
said() {
  grep -a -m1 -E 'ERROR|STOP|forrtl' "runs/$1/log" | sed 's/^ */        /'
}

run_case code105 105
run_case code106 106
run_case tube    300

echo "-- cut-overlap records in bc.txt: refused at set-up --"
for tag in code105 code106; do
  refused "$tag"
  st=$?
  check $st "$tag: exit code $(< "runs/$tag/rc"), the cut-overlap message, no solution written"
  [[ $st -ne 0 ]] && said "$tag"
done
echo "-- control --"
ran tube
st=$?
check $st "the tube without a cut-overlap record: runs"
[[ $st -ne 0 ]] && said tube

if [[ $fail -ne 0 ]]; then echo "CutOverlap: FAILED"; exit 1; fi
echo "CutOverlap: all checks passed"
