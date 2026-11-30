#!/usr/bin/env bash
#===============================================================================
#  The multigrid cycle (FAS): keys, start, checks, ranks
#
#  ./run.sh inert | start | checks | mpi
#  The two-block turbulent flat plate of make_case.py (air, 40 x 32 cells in
#  two blocks of 20 x 32 joined by a connection face; the tables of
#  ../turbulence-smoke/tables) on three grid levels, steady (MUSCL van Leer,
#  HLLC, RK2, cfl 0.4), one thread, Spalart-Allmaras unless said otherwise.
#  Every comparison is of every file of OUTPUT/, byte for byte.
#
#  inert (test Multigrid.NoneInert): cycle = none is the solver without the
#  cycle, whatever the other keys of the cycle say; 5 iterations on each
#  coarse level, then 30 on the finest:
#    plain   no key of the cycle;
#    inert   cycle = none, pre-iter = 3, post-iter = 2, coarse-iter = 7,
#            damp-restriction = 0.5, damp-prolongation = 0.25,
#            cycle-start = 4, cycle-turbulence = .true.,
#            cycle-turbulence-start = 2: every file identical to plain;
#    cycle   the same keys with cycle = w: residual-history.dat differs from
#            that of plain, so that the keys reach the cycle when it is on.
#
#  start (test Multigrid.Start): the cycle from cycle-start, and the RANS
#  equations in it from cycle-turbulence-start, are a restart at that
#  iteration; 5 iterations on each coarse level, 30 on the finest, cycle = w
#  with pre-iter = 2 and post-iter = 0 (a cycle at every even iteration of
#  the running level). Start of the cycle:
#    none    cycle = none;
#    cnever  cycle-start = 1000000, beyond the run: identical to none;
#    clate   cycle-start = 12: no cycle on the coarse levels (5 iterations)
#            and in the iterations 1 to 11 of the finest, a cycle from 12;
#            residual-history.dat differs from that of none;
#    csplit  cycle = none for 10 iterations of the finest level, then a
#            restart from its solution (newrun = .false.) with cycle = w for
#            20 more: its first cycle is that of 12, identical to clate.
#  Start of the RANS equations in the cycle (cycle-start left out):
#    frozen  cycle-turbulence = .false.;
#    never   cycle-turbulence = .true., cycle-turbulence-start = 1000000:
#            identical to frozen;
#    first   cycle-turbulence = .true., no start key: residual-history.dat
#            differs from that of frozen (the RANS equations reach the coarse
#            levels);
#    zero    cycle-turbulence-start = 0, the default: identical to first;
#    late    cycle-turbulence-start = 12: residual-history.dat differs from
#            those of frozen and first;
#    split   cycle-turbulence = .false. for 10 iterations of the finest
#            level, then a restart with cycle-turbulence = .true. and no start
#            key for 20 more: identical to late;
#    trel    cycle-start = 12, cycle-turbulence-start = 4: the RANS equations
#            in the cycle from the iteration 16 (12 + 4);
#    tsplit  cycle-start = 12, cycle-turbulence = .false. for 14 iterations
#            of the finest level, then a restart with cycle-turbulence =
#            .true. and no start key for 16 more: identical to trel (a start
#            counted from the first iteration of the level would differ).
#
#  checks (test Multigrid.Checks): a cycle that cannot work stops, with the
#  reason and a non-zero exit code, and the grid level in the shell line.
#  1. set-up: a. cycle = w with levels = 1; b. pre-iter = 0 and post-iter =
#     0; c. cycle-turbulence = .true. with SSG/LRR; d. cycle = w in a
#     time-accurate run.
#  2. input.ini read again (ini-diter = 200) in a run of 240 iterations of
#     the finest level (no iteration on the coarse ones), changed once
#     residual-history.dat has 10 rows:
#     a. cycle = w written in a run started with cycle = none, ini-error =
#        stop: the run stops at the reading;
#     b. the same with ini-error left out (warn): the reading is not taken,
#        the files are those of the same run without the change;
#     c. pre-iter = 0 and post-iter = 0 written in a run with cycle = w,
#        ini-error = stop: the run stops at the reading.
#     A change that comes after the reading (a host too slow) fails the test.
#  3. the shell line, cycle = w: with level2-iter = level3-iter = 0 the coarse
#     levels serve the cycle only and every line is that of one grid
#     ("ARES | Iter"); with 10 iterations on each coarse level the lines name
#     the level ("ARES Grid Level 3", "... 2", then "... 1").
#
#  mpi (test MPIMultigrid): cycle = w with cycle-turbulence = .true., 5
#  iterations on each coarse level, 30 on the finest, on 1 and on 2 ranks
#  (one block each: the connection face, and the correction of the coarse
#  levels prolongated across it, between the ranks): every file identical;
#  $ARES_MPIEXEC (default mpiexec) runs them.
#  The binary is $ARES_BIN, or bin/ARES of the source tree.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"
BIN="${ARES_BIN:-$HERE/../../bin/ARES}"
[[ -x "$BIN" ]] || { echo "no ARES binary at $BIN (set ARES_BIN)"; exit 1; }
MODE="${1:-}"
MPIEXEC="${ARES_MPIEXEC:-mpiexec}"
case $MODE in
  inert)  NAME=Multigrid.NoneInert ;;
  start)  NAME=Multigrid.Start ;;
  checks) NAME=Multigrid.Checks ;;
  mpi)    NAME=MPIMultigrid ;;
  *)      echo "usage: ./run.sh inert | start | checks | mpi"; exit 1 ;;
esac
# The runs of the mode in runs/<mode>, apart from those of the other modes (ctest may run them together)
R=runs/$MODE

ulimit -s unlimited 2>/dev/null || true
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false

fail=0
check() {
  if [[ $1 -eq 0 ]]; then echo "  [ok  ] $2"; else echo "  [FAIL] $2"; fail=1; fi
}

# case <model>: the inputs of the model in $R/case-<model>/INPUT, which the runs link
case_inputs() {
  local dir=$R/case-$1
  rm -rf "$dir"
  mkdir -p "$dir/INPUT"
  for f in phase.txt thermo.dat transport.dat; do ln -s "../../../../../turbulence-smoke/tables/$f" "$dir/INPUT/$f"; done
  (cd "$dir" && python3 -B "$HERE/make_case.py" case "$1" 3)
}

# ini <tag> <model> <iterations> <newrun> <levels> <lines of the Multigrid section> [lines of the IO section]:
# input.ini of $R/<tag>
ini() {
  local tag=$1 model=$2 iter=$3 newrun=$4 levels=$5 mg=$6 io=${7:-}
  cat > "$R/$tag/input.ini" <<EOF
[ARES-Parameters]
iter-threshold = $iter
newrun = $newrun
res-threshold = 1e-300

[ARES-Physics]
equations = navier-stokes
turbulence = $model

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
sol-diter = 1000000000
shell-diter = 5
sol-variables = transport
$io

[ARES-Turbulence]
Prt = 0.9

[ARES-Multigrid]
levels = $levels
$mg
EOF
}

# new <tag> <model>: an empty run directory $R/<tag> on the inputs of the model
new() {
  rm -rf "$R/$1"
  mkdir -p "$R/$1/OUTPUT"
  ln -s "../case-$2/INPUT" "$R/$1/INPUT"
}

# solve <tag> [ranks]: runs the solver in $R/<tag> (log appended to $R/<tag>/log); its exit code
solve() {
  local ranks=${2:-1}
  if [[ $ranks -gt 1 ]]; then
    (cd "$R/$1" && "$MPIEXEC" -n "$ranks" "$BIN" >> log 2>&1)
  else
    (cd "$R/$1" && "$BIN" >> log 2>&1)
  fi
}

# ran <tag>: the run ended with its solution, without NaN
ran() {
  [[ -f $R/$1/OUTPUT/field.tec ]] && ! grep -a -q 'NaN' "$R/$1/log"
}

# same <tag a> <tag b>: every file of OUTPUT/ of a and b identical, byte for byte (and the same files)
same() {
  local a=$R/$1/OUTPUT b=$R/$2/OUTPUT f
  [[ "$(cd "$a" && ls)" == "$(cd "$b" && ls)" ]] || return 1
  for f in $(cd "$a" && ls); do cmp -s "$a/$f" "$b/$f" || return 1; done
}

# differs <tag a> <tag b>: residual-history.dat of a and b differ
differs() {
  ! cmp -s "$R/$1/OUTPUT/residual-history.dat" "$R/$2/OUTPUT/residual-history.dat"
}

COARSE=$'level2-iter = 5\nlevel3-iter = 5'

if [[ $MODE == inert ]]; then
  case_inputs SA > /dev/null || { echo "$NAME: FAILED (case generation)"; exit 1; }
  KEYS=$'pre-iter = 3\npost-iter = 2\ncoarse-iter = 7\ndamp-restriction = 0.5\ndamp-prolongation = 0.25'
  KEYS+=$'\ncycle-start = 4\ncycle-turbulence = .true.\ncycle-turbulence-start = 2'
  for t in plain inert cycle; do new $t SA; done
  ini plain SA 30 .true. 3 "$COARSE"
  ini inert SA 30 .true. 3 "$COARSE"$'\ncycle = none\n'"$KEYS"
  ini cycle SA 30 .true. 3 "$COARSE"$'\ncycle = w\n'"$KEYS"
  for t in plain inert cycle; do
    solve $t; ran $t || { echo "  [FAIL] the run $t did not complete (see $R/$t/log)"; fail=1; }
  done
  if [[ $fail -eq 0 ]]; then
    same plain inert;  check $? "cycle = none with the other keys of the cycle: the files of the run without them"
    differs plain cycle; check $? "the same keys with cycle = w: another residual history (the keys reach the cycle)"
  fi

elif [[ $MODE == start ]]; then
  case_inputs SA > /dev/null || { echo "$NAME: FAILED (case generation)"; exit 1; }
  W=$'cycle = w\npre-iter = 2\npost-iter = 0'
  T=$'cycle-turbulence = .true.'
  # one run of 30 iterations of the finest level: <tag> <lines of the cycle>
  one() { new "$1" SA; ini "$1" SA 30 .true. 3 "$COARSE"$'\n'"$2"; solve "$1"; ran "$1"; }
  # a run of n1 iterations, then a restart of n2 from its solution: <tag> <n1> <lines> <n2> <lines of the restart>
  split() {
    new "$1" SA
    ini "$1" SA "$2" .true. 3 "$COARSE"$'\n'"$3"; solve "$1"; ran "$1" || return 1
    ini "$1" SA "$4" .false. 3 "$COARSE"$'\n'"$5"; solve "$1"; ran "$1"
  }
  ok=0
  one none   'cycle = none'                                  || ok=1
  one cnever "$W"$'\ncycle-start = 1000000'                  || ok=1
  one clate  "$W"$'\ncycle-start = 12'                       || ok=1
  split csplit 10 'cycle = none' 20 "$W"                     || ok=1
  one frozen "$W"                                            || ok=1
  one never  "$W"$'\n'"$T"$'\ncycle-turbulence-start = 1000000' || ok=1
  one first  "$W"$'\n'"$T"                                   || ok=1
  one zero   "$W"$'\n'"$T"$'\ncycle-turbulence-start = 0'    || ok=1
  one late   "$W"$'\n'"$T"$'\ncycle-turbulence-start = 12'   || ok=1
  split split 10 "$W" 20 "$W"$'\n'"$T"                        || ok=1
  one trel   "$W"$'\ncycle-start = 12\n'"$T"$'\ncycle-turbulence-start = 4' || ok=1
  split tsplit 14 "$W"$'\ncycle-start = 12' 16 "$W"$'\ncycle-start = 12\n'"$T" || ok=1
  if [[ $ok -ne 0 ]]; then
    echo "  [FAIL] a run did not complete (see $R/*/log)"; fail=1
  else
    same none cnever;     check $? "cnever (cycle-start beyond the run): the files of none"
    differs none clate;   check $? "clate (cycle-start = 12): another residual history than none"
    same clate csplit;    check $? "csplit (10 iterations without the cycle, a restart with it): the files of clate"
    same frozen never;    check $? "never (cycle-turbulence-start beyond the run): the files of frozen"
    differs frozen first; check $? "first (cycle-turbulence = .true.): another residual history than frozen"
    same first zero;      check $? "zero (cycle-turbulence-start = 0, the default): the files of first"
    differs frozen late && differs first late
    check $? "late (cycle-turbulence-start = 12): another residual history than frozen and first"
    same late split;      check $? "split (10 iterations frozen, a restart with the RANS equations): the files of late"
    same trel tsplit;     check $? "tsplit (cycle-start 12, 14 iterations frozen, a restart): the files of trel (12 + 4)"
  fi

elif [[ $MODE == checks ]]; then
  case_inputs SA > /dev/null && case_inputs SSGLRR > /dev/null || { echo "$NAME: FAILED (case generation)"; exit 1; }
  echo "-- 1. the set-up --"
  # stops <tag> <reason>: the run stopped with a non-zero exit code, its log naming the reason
  stops() { [[ $1 -ne 0 ]] && grep -a -q -- "$3" "$R/$2/log"; }
  new s1a SA; ini s1a SA 30 .true. 1 'cycle = w'; solve s1a
  stops $? s1a 'needs the coarser grid levels';      check $? "a. cycle = w with levels = 1"
  new s1b SA; ini s1b SA 30 .true. 3 $'cycle = w\npre-iter = 0\npost-iter = 0'; solve s1b
  stops $? s1b 'needs pre-iter + post-iter';         check $? "b. pre-iter = 0 and post-iter = 0"
  new s1c SSGLRR; ini s1c SSGLRR 30 .true. 3 $'cycle = w\ncycle-turbulence = .true.'; solve s1c
  stops $? s1c 'needs a RANS model of one or two';   check $? "c. cycle-turbulence = .true. with SSG/LRR"
  new s1d SA; ini s1d SA 30 .true. 3 'cycle = w'; sed -i 's/^time-accurate = .false.$/time-accurate = .true./' $R/s1d/input.ini
  solve s1d
  stops $? s1d 'supported only for steady';          check $? "d. cycle = w in a time-accurate run"

  echo "-- 2. input.ini read again --"
  LONE=$'level2-iter = 0\nlevel3-iter = 0'
  # change <tag> <sed expression>: runs the solver in the background, applies the expression to input.ini once
  # residual-history.dat has 10 rows; its exit code, or 99 when the change came after the reading
  change() {
    local h=$R/$1/OUTPUT/residual-history.dat pid rows=0
    (cd "$R/$1" && exec "$BIN" >> log 2>&1) &
    pid=$!
    while kill -0 $pid 2>/dev/null; do
      rows=$( [[ -f $h ]] && wc -l < "$h" || echo 0 )
      [[ $rows -ge 10 ]] && break
      sleep 0.02
    done
    sed -i "$2" "$R/$1/input.ini"
    rows=$( [[ -f $h ]] && wc -l < "$h" || echo 0 )
    wait $pid
    local rc=$?
    [[ $rows -ge 200 ]] && return 99
    return $rc
  }
  new ref SA; ini ref SA 240 .true. 3 $'cycle = none\n'"$LONE" 'ini-diter = 200'; solve ref
  ran ref; check $? "the run without the change completes"
  new r2a SA; ini r2a SA 240 .true. 3 $'cycle = none\n'"$LONE" $'ini-diter = 200\nini-error = stop'
  change r2a 's/^cycle = none$/cycle = w/'; rc=$?
  [[ $rc -eq 99 ]] && echo "  host too slow: input.ini changed after its reading"
  stops $rc r2a 'cannot be switched on during the run'; check $? "a. cycle = w written in a run started without it: stop"
  new r2b SA; ini r2b SA 240 .true. 3 $'cycle = none\n'"$LONE" 'ini-diter = 200'
  change r2b 's/^cycle = none$/cycle = w/'; rc=$?
  [[ $rc -eq 99 ]] && echo "  host too slow: input.ini changed after its reading"
  [[ $rc -eq 0 ]] && grep -a -q 'cannot be switched on during the run' $R/r2b/log && same ref r2b
  check $? "b. the same with ini-error = warn: not taken, the files of the run without the change"
  new r2c SA; ini r2c SA 240 .true. 3 $'cycle = w\n'"$LONE" $'ini-diter = 200\nini-error = stop'
  change r2c 's/^cycle = w$/cycle = w\npre-iter = 0\npost-iter = 0/'; rc=$?
  [[ $rc -eq 99 ]] && echo "  host too slow: input.ini changed after its reading"
  stops $rc r2c 'needs pre-iter + post-iter'; check $? "c. pre-iter = 0 and post-iter = 0 written in a run with the cycle: stop"

  echo "-- 3. the shell line --"
  new l0 SA; ini l0 SA 30 .true. 3 $'cycle = w\n'"$LONE"; solve l0
  ran l0 && [[ -z "$(grep -a 'Iter =' $R/l0/log | grep -av '^ARES | Iter')" ]]
  check $? "level2-iter = level3-iter = 0: every line that of one grid (ARES | Iter)"
  new l10 SA; ini l10 SA 30 .true. 3 $'cycle = w\nlevel2-iter = 10\nlevel3-iter = 10'; solve l10
  ran l10 && [[ "$(grep -a 'Iter =' $R/l10/log | sed 's/ | Iter.*//' | uniq | tr '\n' ',')" == \
                "ARES Grid Level 3,ARES Grid Level 2,ARES Grid Level 1," ]]
  check $? "10 iterations on each coarse level: the lines name the level (3, 2, then 1)"

elif [[ $MODE == mpi ]]; then
  case_inputs SA > /dev/null || { echo "$NAME: FAILED (case generation)"; exit 1; }
  for r in 1 2; do
    new np$r SA; ini np$r SA 30 .true. 3 "$COARSE"$'\ncycle = w\ncycle-turbulence = .true.'
    solve np$r $r; ran np$r || { echo "  [FAIL] the run on $r rank(s) did not complete (see $R/np$r/log)"; fail=1; }
  done
  if [[ $fail -eq 0 ]]; then
    same np1 np2; check $? "cycle = w with cycle-turbulence: 2 ranks give the files of 1 rank bit for bit"
  fi
fi

if [[ $fail -ne 0 ]]; then echo "$NAME: FAILED"; exit 1; fi
echo "$NAME: all checks passed"
