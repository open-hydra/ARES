#!/bin/bash -
#===============================================================================
#          FILE: ARES.sh
#   DESCRIPTION: turbulent flat plate of the NASA Turbulence Modeling Resource
#                (TMR) on three grids of the TMR family (35x25, 69x49 and
#                137x97 nodes), with the Spalart-Allmaras, SST, Wilcox 2006
#                and SSG/LRR-omega models: the case of MOSE
#                (test/2D/viscous/flat-plate-turbulent-tmr), with HLLC and the
#                primitive update
#
#   Every run has its own folder, RUN/<model>-<grid>: make_case.py writes its
#   INPUT/ic.tec and INPUT/bc.txt, input-<model>.ini its input.ini with the
#   iterations of the form, and tables/ its gas (links in INPUT/).
#
#   test [model ...] (full form): the runs of the models named (all four when
#     none is) on the three grids from the uniform field, 300 000 iterations
#     each, a numbered solution every 20 000 (long: use -p, and -j to run
#     several at a time);
#   testfast [model ...] (short form): for each model named (all four when
#     none is), a restart of 5000 iterations from the converged 35x25 solution of
#     the full form (reference/field-35x25-<model>.tec), in RUN/<model>-35x25-short;
#   solve <model> <grid>: one run of the full form;
#   kill: stops the task started with -b.
#   test and testfast end with python3 -B verify.py (output also in RUN/verify.log;
#   -n skips it). -b detaches the task from the terminal (setsid + nohup): it goes
#   on after the terminal is closed or the user logs out.
#   verify.py reads RUN/form.txt, which this script writes, and checks the form;
#   verify.py --full <model> ... checks the full form from the runs in RUN/,
#   verify.py --short <model> ... the short-form runs of those models, and
#   verify.py --reference the criteria of the V&V page from the stored results.
#
#   The solver is bin/ARES of the repository, copied into bin/ of the case when
#   it differs. A build that links MPI needs its runtime in the environment
#   (Intel MPI: source <oneAPI>/mpi/<version>/env/vars.sh), also for one process.
#===============================================================================
function print_usage {
  echo
  echo "Tasks"
  echo " test [model ...]      -->     full form: the models named (default SA, SST, Wilcox2006, SSGLRR) on"
  echo "                               35x25, 69x49, 137x97, from the uniform field"
  echo " testfast [model ...]  -->     short form: each model restarted from reference/field-35x25-<model>.tec"
  echo " solve <model> <grid>  -->     one run of the full form, e.g. solve SA 35x25"
  echo " kill                  -->     stop the task started with -b"
  echo
  echo "Options (before the task)"
  echo " -p | --parallel <n>   -->     each run with <n> OpenMP threads (default 1)"
  echo " -j | --jobs <n>       -->     <n> runs at a time (default 1: one after the other)"
  echo " -i | --iterations <n> -->     iterations of each run (test and solve: 300000, a numbered"
  echo "                               solution every n/15; testfast: 5000)"
  echo " -b | --background     -->     run the task in the background, detached from the terminal (it goes on"
  echo "                               after the terminal is closed or the user logs out): log in RUN/ARES.log,"
  echo "                               PID in RUN/.ID"
  echo " -n | --no-verify      -->     test and testfast: do not run verify.py at the end"
  echo
  exit 1
}

cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
MASTERDIR=../../
MASTER=$MASTERDIR/bin/ARES
LOCAL=./bin/ARES
MODELS="SA SST Wilcox2006 SSGLRR"
GRIDS="35x25 69x49 137x97"
ITER_FULL=300000
ITER_SHORT=5000

NTHREADS=1
NJOBS=1
ITER=""
BG=0
VERIFY=1
ARGS=()
while test $# -gt 0; do
  if [ x"$1" == x"--" ]; then shift; break; fi
  case $1 in
    -p | --parallel)   NTHREADS=$2; ARGS+=("$1" "$2"); shift 2 ;;
    -j | --jobs)       NJOBS=$2; ARGS+=("$1" "$2"); shift 2 ;;
    -i | --iterations) ITER=$2; ARGS+=("$1" "$2"); shift 2 ;;
    -n | --no-verify)  VERIFY=0; ARGS+=("$1"); shift ;;
    -b | --background) BG=1; shift ;;
    -h | --help)       print_usage ;;
    * ) break ;;
  esac
done
[[ $# == 0 ]] && print_usage
[[ -z $ITER || $ITER =~ ^[1-9][0-9]*$ ]] || { echo "ARES.sh: --iterations must be a positive integer"; exit 1; }
[[ $NTHREADS =~ ^[1-9][0-9]*$ ]] || { echo "ARES.sh: --parallel must be a positive integer"; exit 1; }
[[ $NJOBS =~ ^[1-9][0-9]*$ ]] || { echo "ARES.sh: --jobs must be a positive integer"; exit 1; }

if [[ $1 == kill ]]; then
  [[ -f RUN/.ID ]] || { echo "ARES.sh: no RUN/.ID (no task started with -b)"; exit 1; }
  read -r PID < RUN/.ID
  kill -- -"$PID" 2>/dev/null || kill "$PID"   # the task and its runs (one process group)
  exit $?
fi

# A task started with -b that is still running owns RUN/: a second one would rebuild its run folders
if [[ $1 == solve || $1 == test || $1 == testfast ]] && [[ -f RUN/.ID && -z $ARES_SH_DETACHED ]]; then
  read -r PID < RUN/.ID
  if [[ -n $PID ]] && kill -0 "$PID" 2>/dev/null; then
    echo "ARES.sh: the task started with -b is still running (PID $PID, log RUN/ARES.log): wait for it or './ARES.sh kill'"
    exit 1
  fi
fi

if [[ $BG == 1 ]]; then
  mkdir -p RUN
  rm -f RUN/.ID
  # The task runs in a session of its own (setsid), without the terminal, so that closing the terminal or logging out
  # does not stop it. SIGHUP is ignored from here on (trap, then nohup): the child inherits it, so a hang-up that comes
  # before setsid has taken effect does not stop it either. The task writes its PID (its process group) in RUN/.ID.
  trap '' HUP
  ARES_SH_DETACHED=1 setsid nohup "./$(basename "${BASH_SOURCE[0]}")" "${ARGS[@]}" "$@" > RUN/ARES.log 2>&1 < /dev/null &
  for _ in $(seq 50); do [[ -s RUN/.ID ]] && break; sleep 0.1; done
  if [[ ! -s RUN/.ID ]]; then echo "ARES.sh: the background task did not start (see RUN/ARES.log)"; exit 1; fi
  echo "ARES.sh: $* in the background, PID $(cat RUN/.ID): log in RUN/ARES.log, './ARES.sh kill' stops it"
  exit 0
fi
[[ -n $ARES_SH_DETACHED ]] && echo $$ > RUN/.ID   # the task started with -b: its PID, the id of its process group

# one_run <model> <grid> <folder> <iterations> <sol-diter> <newrun>
function one_run {
  local model=$1 grid=$2 dir=$3 iter=$4 diter=$5 newrun=$6 f rc
  rm -rf "$dir"
  mkdir -p "$dir/INPUT" "$dir/OUTPUT"
  python3 -B make_case.py --model "$model" --grid "$grid" --out "$dir" > /dev/null || return 1
  for f in phase.txt thermo.dat transport.dat; do
    ln -sfn ../../../tables/$f "$dir/INPUT/$f"
  done
  sed -e "s/^iter-threshold.*/iter-threshold = $iter/" -e "s/^newrun.*/newrun         = $newrun/" \
      -e "s/^sol-diter\( *\)=.*/sol-diter\1= $diter/" "input-$model.ini" > "$dir/input.ini"
  if [[ $newrun == false ]]; then
    cp "reference/field-35x25-$model.tec" "$dir/OUTPUT/field.tec" || return 1
  fi
  ( cd "$dir" && ../../$LOCAL > log.txt 2> err.txt )
  rc=$?
  echo "  $dir: exit code $rc, $(command grep -a -E '^ *Iterations' "$dir/log.txt" | tail -1 | tr -s ' ')"
  if [[ $rc != 0 ]]; then tail -20 "$dir/log.txt" "$dir/err.txt"; return 1; fi
}

# run_all <model:grid:folder:iterations:sol-diter:newrun> ...: NJOBS runs at a time
function run_all {
  local spec model grid dir iter diter newrun running=0 status=0
  for spec in "$@"; do
    IFS=: read -r model grid dir iter diter newrun <<< "$spec"
    one_run "$model" "$grid" "$dir" "$iter" "$diter" "$newrun" &
    running=$(( running + 1 ))
    if (( running >= NJOBS )); then
      wait -n || status=1
      running=$(( running - 1 ))
    fi
  done
  while (( running > 0 )); do
    wait -n || status=1
    running=$(( running - 1 ))
  done
  return $status
}

if [[ $1 == solve || $1 == test || $1 == testfast ]]; then
  ulimit -s unlimited
  export KMP_STACKSIZE=100M
  export OMP_NUM_THREADS=$NTHREADS
  export OMP_PROC_BIND=false   # no pinning: runs launched side by side spread over the cores
  mkdir -p bin RUN
  if [[ -f $MASTER ]] && ! cmp -s "$MASTER" "$LOCAL"; then
    cp "$MASTER" "$LOCAL.new" && mv -f "$LOCAL.new" "$LOCAL"   # not over a running binary
  fi
  [[ -x $LOCAL ]] || { echo "ARES.sh: no solver at $MASTER (build ARES first: ./install.sh compile)"; exit 1; }
  if ldd "$LOCAL" 2>/dev/null | grep -q "not found"; then
    echo "ARES.sh: $LOCAL misses libraries (for a build with Intel MPI: source <oneAPI>/mpi/<version>/env/vars.sh):"
    ldd "$LOCAL" | grep "not found"
    exit 1
  fi
  status=0
  TASK=$1
  RUNS=()
  if [[ $1 == testfast ]]; then
    shift
    for MODEL in "$@"; do [[ " $MODELS " == *" $MODEL "* ]] || print_usage; done
    [[ $# -gt 0 ]] && MODELS="$*"
    for MODEL in $MODELS; do
      [[ -f reference/field-35x25-$MODEL.tec ]] || { echo "ARES.sh: reference/field-35x25-$MODEL.tec missing:" \
        "run the full form first ('./ARES.sh test', 'python3 -B verify.py', then copy RUN/reference/ to reference/)"; exit 1; }
    done
    ITER=${ITER:-$ITER_SHORT}
    echo "testfast $ITER $MODELS" > RUN/form.txt
    for MODEL in $MODELS; do RUNS+=("$MODEL:35x25:RUN/$MODEL-35x25-short:$ITER:1000000000:false"); done
  else
    ITER=${ITER:-$ITER_FULL}
    DITER=$(( ITER / 15 > 0 ? ITER / 15 : 1 ))
    if [[ $1 == solve ]]; then
      [[ " $MODELS " == *" $2 "* && " $GRIDS " == *" $3 "* ]] || print_usage
      RUNS=("$2:$3:RUN/$2-$3:$ITER:$DITER:true")
      echo "solve $ITER" > RUN/form.txt
    else
      shift
      for MODEL in "$@"; do [[ " $MODELS " == *" $MODEL "* ]] || print_usage; done
      [[ $# -gt 0 ]] && MODELS="$*"
      for MODEL in $MODELS; do for GRID in $GRIDS; do RUNS+=("$MODEL:$GRID:RUN/$MODEL-$GRID:$ITER:$DITER:true"); done; done
      echo "test $ITER $MODELS" > RUN/form.txt
    fi
  fi
  echo "ARES.sh: ${#RUNS[@]} run(s), $NJOBS at a time, $NTHREADS thread(s) each, $(date)"
  run_all "${RUNS[@]}" || status=1
  echo "ARES.sh: runs done, $(date)"
  # The check of the form (test, testfast): verify.py, its output also in RUN/verify.log
  if [[ $TASK != solve && $VERIFY == 1 ]]; then
    if [[ $status != 0 ]]; then
      echo "ARES.sh: a run failed (above): verify.py not run"
    else
      echo "ARES.sh: python3 -B verify.py (output also in RUN/verify.log)"
      python3 -B verify.py 2>&1 | tee RUN/verify.log
      status=${PIPESTATUS[0]}
    fi
  fi
  echo "ARES.sh: done, exit status $status, $(date)"
  exit $status
fi
print_usage
