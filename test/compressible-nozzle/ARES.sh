#!/bin/bash -
#===============================================================================
#
#          FILE: ARES.sh
#
#         USAGE: run "./ARES.sh [options]" in the current shell
#
#   DESCRIPTION: A script to compile and run ARES
#===============================================================================

function print_usage {
  echo
  echo "Tasks"
  echo " compile               -->     compile accordingly with the presets file"
  echo " solve                 -->     run ARES"
  echo " kill                  -->     kill the process"
  echo
  echo "Solver options"
  echo " -b | --background     -->     launch solver in background"
  echo " -p | --parallel <n>   -->     launch solver with <n> OpenMP threads"
  echo " -m | --mpi <n>        -->     launch solver with <n> MPI processes"
  echo
  exit 1
}

# Directories and files definition
MASTERDIR=./../../
MASTER=$MASTERDIR/bin/ARES
LOCAL=./bin/ARES

# Default Options
BG=0
NTHREADS=1
NPROCS=1

# Parse command-line options
while test $# -gt 0; do
  if [ x"$1" == x"--" ]; then
    # detect argument termination
    shift
    break
  fi
  case $1 in

    -b | --background)
        #echo " -> Background"
        BG=1
        shift
        ;;
    -p | --parallel)
        #echo " -> OpenMP($2)"
        NTHREADS=$2
        shift 2
        ;;
    -m | --mpi)
        #echo " -> MPI($2)"
        NPROCS=$2
        shift 2
        ;;
    -h | --help)
        print_usage
        shift
        ;;
    * )
      break
      ;;
  esac
done
[[ $# == 0 ]] && print_usage

DIR=$(pwd)

if [[ $1 == compile ]]; then
  mkdir -p bin
  rm -f $LOCAL
  cd $MASTERDIR
  ./install.sh compile
  cd $DIR
  cp $MASTER $LOCAL
fi
   
if [[ $1 == solve ]]; then
  mkdir -p OUTPUT bin

  # ATLAS (GPB, ICB, BCB) scrive i dati del caso in fromATLAStoSolver/, ARES li legge da INPUT/ senza il prefisso
  # della fase (parahydrogen-thermo.dat -> thermo.dat): vanno in INPUT/ i file che ATLAS ha scritto dopo l'ultima copia
  if [[ -d fromATLAStoSolver ]]; then
    mkdir -p INPUT
    for f in fromATLAStoSolver/*; do
      [[ -f $f ]] && cp -uv "$f" "INPUT/$(basename "${f##*-}")"
    done
  fi

  ulimit -s unlimited
  export KMP_STACKSIZE=100M
  export OMP_NUM_THREADS=$NTHREADS

  # Eseguibile: sempre quello del master, copiato quando differisce dalla copia locale (anche se piu' vecchio:
  # una copia locale piu' recente ma di un'altra build non deve restare in uso)
  if [[ -f $MASTER ]] && ! cmp -s "$MASTER" "$LOCAL"; then
    cp "$MASTER" "$LOCAL"
  fi

  # Costruisci il comando base
  if [[ $NPROCS -gt 1 ]]; then
    # MPI: mpirun assegna a ogni rank NTHREADS core DISGIUNTI; il pinning OpenMP
    # qui serve solo per la localita' dei thread dentro il set di core del rank.
    export OMP_PROC_BIND=close
    export OMP_PLACES=cores
    # Le opzioni di mappatura dipendono dal lanciatore: Intel MPI (quello della build) vuole
    # I_MPI_PIN_DOMAIN=omp (un dominio di OMP_NUM_THREADS core per rank), Open MPI --map-by.
    if mpirun --version 2>&1 | grep -qi intel; then
      CMD="mpirun -np $NPROCS -genv I_MPI_PIN_DOMAIN=omp $LOCAL"
    else
      CMD="mpirun -np $NPROCS --map-by socket:PE=$NTHREADS $LOCAL"
    fi
  else
    # OpenMP puro: NIENTE pinning. Con OMP_PROC_BIND=close+OMP_PLACES=cores ogni
    # processo lanciato separatamente fisserebbe i thread sugli stessi primi
    # NTHREADS core: piu' run in parallelo si accalcano la' e i restanti core
    # restano liberi. Lasciando il bind allo scheduler i run si distribuiscono.
    export OMP_PROC_BIND=false
    CMD="$LOCAL"
  fi

  # Run the solver
  if [[ $BG == 0 ]]; then
    $CMD
  else
    $CMD 2>errors_file >logfile &
    echo $! > .ID
  fi
fi

if [[ $1 == kill ]]; then
read PID < .ID && kill $PID
fi
