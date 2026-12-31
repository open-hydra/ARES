#!/usr/bin/env bash
#===============================================================================
#  A disk that is full: what is lost, and when the run stops
#
#  A solution that cannot be written is a warning and the run goes on; the third
#  in a row stops it. A row of residual-history.dat or of a probe file that
#  cannot be written is lost with a warning, and the file keeps whole rows only.
#  The coarse flat plate of turbulence-smoke/, as AtomicOutput, and a folder at the
#  temporary name of the field, which makes it unwritable:
#  - three in a row: a run of 20 iterations with an output every 2 stops at the
#    iteration 6 with exit status 1 and a message, the field of the run before
#    stays;
#  - two and the end: outputs at 3 and 6 and the end at 8, none written: the
#    run ends normally;
#  - counted in a row: of the outputs of a run (vtk), every third is written (a
#    mkdir put first on the PATH, which ARES calls before each vtk output, makes
#    and removes the folder): the run goes to its end;
#  - rows: with the size of the files limited, once the run has written its
#    first rows, to 1000 bytes above them, the run goes to its end; the
#    residual history and the probe hold the first rows of a run without the
#    limit, whole, with one warning each and the number of the rows lost;
#  - the driver test/unit/rows_check.f90 (ARES_ROWS_BIN): the same rows when the
#    space comes back, byte for byte.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"
BIN="${ARES_BIN:-$HERE/../../bin/ARES}"
DRIVER="${ARES_ROWS_BIN:-$HERE/../../build/test/rows_check}"
[[ -x "$BIN" ]] || { echo "no ARES binary at $BIN (set ARES_BIN)"; exit 1; }
SMOKE=$HERE/../turbulence-smoke

ulimit -s unlimited 2>/dev/null || true
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false

FAILS=0
fail() { echo "  [FAIL] $*"; FAILS=$((FAILS + 1)); }
ok()   { echo "  [ok  ] $*"; }

# write_input <iterations> <sol-diter> <sol-format>
write_input() {
cat > input.ini <<EOF
[ARES-Parameters]
iter-threshold = $1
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
sol-diter = $2
res-diter = 1
shell-diter = 1000000000

[ARES-Turbulence]
Prt = 0.9

[ARES-Probes]
probe1 = middle

[middle]
variables = p T u v
diter = 1
index-position = 1 4 4 1
EOF
}

last_iteration() { awk 'NF > 0 && $1 ~ /^[0-9]+$/ {n = $1} END {print n + 0}' OUTPUT/residual-history.dat; }
count() { grep -cE "$1" "$2"; }
FIELD=' \[WARNING\] OUTPUT/field\.(tec|vtm) was not written'
STOP='STOP: 3 solution outputs in a row were not written'

rm -rf runs; mkdir -p runs/INPUT
for f in phase.txt thermo.dat transport.dat; do ln -s "$SMOKE/tables/$f" "runs/INPUT/$f"; done
cd runs
python3 -B "$SMOKE/make_case.py" case SA > /dev/null || { echo "FullDisk: FAIL - case generation"; exit 1; }

#-------------------------------------------------------------------------------
echo "--- three solutions in a row not written: the run stops"
rm -rf OUTPUT; mkdir -p OUTPUT
write_input 2 1000 "tecplot ascii"
"$BIN" > first.log 2>&1 || fail "first run exited $?"
md5sum OUTPUT/field.tec > before.md5
mkdir OUTPUT/field.part.tec
write_input 20 2 "tecplot ascii"
"$BIN" > three.log 2>&1; st=$?
n=$(count "$FIELD" three.log); last=$(last_iteration)
if [[ $st -eq 1 && $n -eq 3 && $last -eq 6 ]] && grep -q "$STOP" three.log; then ok "stopped at iteration 6 (exit 1), 3 warnings"
else fail "exit $st, $n warnings of the field, last iteration $last (expected 1, 3, 6)"; tail -4 three.log; fi
if md5sum --status -c before.md5; then ok "the field of the run before stays"; else fail "OUTPUT/field.tec changed"; fi

#-------------------------------------------------------------------------------
echo "--- two not written, and the end of the run"
rm -rf OUTPUT; mkdir -p OUTPUT/field.part.tec
write_input 8 3 "tecplot ascii"
"$BIN" > two.log 2>&1; st=$?
n=$(count "$FIELD" two.log); last=$(last_iteration)
if [[ $st -eq 0 && $n -eq 3 && $last -eq 8 ]] && ! grep -q 'STOP:' two.log; then ok "the run went to its end (iteration 8), 3 warnings"
else fail "exit $st, $n warnings of the field, last iteration $last (expected 0, 3, 8)"; tail -4 two.log; fi

#-------------------------------------------------------------------------------
echo "--- a solution written in between"
REAL_MKDIR=$(command -v mkdir)
rm -rf shim OUTPUT; mkdir -p shim OUTPUT
# three calls an output: the field, the wall and the diagnostic
cat > shim/mkdir <<EOS
#!/bin/sh
"$REAL_MKDIR" "\$@" || exit \$?
echo call >> "$HERE/runs/shim/calls"
n=\$(wc -l < "$HERE/runs/shim/calls")
if [ \$(( ((n - 1) / 3 + 1) % 3 )) -eq 0 ]; then rmdir OUTPUT/field.part.vtm 2>/dev/null
else "$REAL_MKDIR" -p OUTPUT/field.part.vtm; fi
exit 0
EOS
chmod +x shim/mkdir
write_input 12 1 "vtk raw"
PATH="$HERE/runs/shim:$PATH" "$BIN" > between.log 2>&1; st=$?
n=$(count "$FIELD" between.log); last=$(last_iteration); calls=$(wc -l < shim/calls)
if [[ $st -eq 0 && $n -eq 8 && $last -eq 12 && $calls -eq 36 ]]; then ok "8 of 12 solutions not written, never 3 in a row: the run went to its end"
else fail "exit $st, $n warnings of the field, last iteration $last, $calls mkdir calls (expected 0, 8, 12, 36)"; tail -4 between.log; fi

#-------------------------------------------------------------------------------
echo "--- rows of the residual history and of a probe"
rm -rf OUTPUT; mkdir -p OUTPUT
write_input 400 1000 "tecplot ascii"
"$BIN" > whole.log 2>&1 || fail "run without the limit exited $?"
cp OUTPUT/residual-history.dat whole-history.dat; cp OUTPUT/middle.txt whole-probe.txt
rm -rf OUTPUT; mkdir -p OUTPUT
# The log goes through a pipe, which has no size limit; the signal of the limit is held back, or it would end the run
python3 -B - "$BIN" OUTPUT/residual-history.dat OUTPUT/middle.txt > rows.log 2>&1 <<'EOP'
import os, resource, signal, subprocess, sys, time
# <solver> <file of rows> ...: the limit comes when the files have their first rows, 1000 bytes above the longest of them: an
# MPI library makes files of its own when it starts. The run is held while it is set.
def mask():
    signal.pthread_sigmask(signal.SIG_BLOCK, [signal.SIGXFSZ])
exe, files = sys.argv[1], sys.argv[2:]
size = lambda f: os.path.getsize(f) if os.path.isfile(f) else 0
p = subprocess.Popen([exe], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, preexec_fn=mask)
while not all(size(f) > 0 for f in files) and not os.path.isfile('OUTPUT/field.tec'):
    if p.poll() is not None:
        sys.exit('the run ended before its first rows:\n' + p.communicate()[0].decode(errors='replace')[-600:])
    time.sleep(0.001)
p.send_signal(signal.SIGSTOP)
if not os.WIFSTOPPED(os.waitpid(p.pid, os.WUNTRACED)[1]):
    sys.exit('the run ended before the limit was set')
resource.prlimit(p.pid, resource.RLIMIT_FSIZE, (max(size(f) for f in files) + 1000, resource.getrlimit(resource.RLIMIT_FSIZE)[1]))
p.send_signal(signal.SIGCONT)
sys.stdout.write(p.communicate()[0].decode(errors='replace'))
sys.exit(p.returncode if p.returncode >= 0 else 128 - p.returncode)
EOP
st=$?
if [[ $st -eq 0 ]]; then ok "the run went to its end"; else fail "exited $st"; tail -4 rows.log; fi
for f in "residual-history.dat whole-history.dat" "middle.txt whole-probe.txt"; do
  set -- $f
  size=$(cat "OUTPUT/$1" 2>/dev/null | wc -c); all=$(wc -c < "$2")
  if [[ $size -gt 0 && $size -lt $all ]] && head -c "$size" "$2" | cmp -s - "OUTPUT/$1" && [[ $(tail -c 1 "OUTPUT/$1" | od -An -c | tr -d ' ') == '\n' ]]
  then ok "$1: whole rows only, the first of the run without the limit ($(wc -l < "OUTPUT/$1") of $(wc -l < "$2") lines)"
  else fail "$1: $size bytes, not the first whole rows of the $all of the run without the limit"; fi
  a=$(count " \[WARNING\] a row of OUTPUT/$1 was not written \(status [1-9][0-9]*\)" rows.log)
  b=$(count " \[WARNING\] [1-9][0-9]* row\(s\) of OUTPUT/$1 lost" rows.log)
  if [[ $a -eq 1 && $b -eq 1 ]]; then ok "$1: one warning, and the number of the rows lost"; else fail "$1: $a warnings and $b numbers of rows lost (expected 1 and 1)"; fi
done

#-------------------------------------------------------------------------------
echo "--- rows when the space comes back"
if [[ ! -x "$DRIVER" ]]; then
  fail "no driver at $DRIVER (ARES_ROWS_BIN)"
else
  "$DRIVER" 2>&1 | cat > driver.log; st=${PIPESTATUS[0]}   # a pipe: the driver limits the size of its files
  n=$(count '^PASS' driver.log)
  if [[ $st -eq 0 && $n -eq 19 ]]; then ok "$n checks of the driver"; else fail "driver: exit $st, $n of 19 checks pass"; grep '^FAIL' driver.log; fi
fi

if [[ $FAILS -gt 0 ]]; then
  echo "FullDisk: FAILED ($FAILS checks)"
  exit 1
fi
echo "FullDisk: all checks passed"
