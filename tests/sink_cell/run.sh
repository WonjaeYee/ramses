#!/bin/bash
# Build and run one tests/sink_cell case.
#   bash run.sh <case> [nproc=4] [extra make variables...]
#   <case>: be_static | be_collapse | sis_collapse
# Builds a plain-hydro sink executable with the patched condinit/eos into ./build
# (once), runs it in ./run_<case>_np<nproc>, then calls analyze.py.
# Environment: PYTHON (default python3, needs numpy + matplotlib), MPIF90 (default mpif90).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
CASE=$1; NP=${2:-4}; shift || true; shift || true
[ -f "$HERE/$CASE.nml" ] || { echo "no $HERE/$CASE.nml"; exit 1; }
PY=${PYTHON:-python3}

B=$HERE/build
mkdir -p "$B"
if [ ! -x "$B/ramses_sinkcell3d" ]; then
  # bin_new-makefile/Makefile with absolute source paths; -mcmodel=medium is not valid on arm64
  sed "s|\.\./|$ROOT/|g" "$ROOT/bin_new-makefile/Makefile" | sed 's/ -mcmodel=medium//' > "$B/Makefile"
  (cd "$B" && make COMPILER=GNU MPIF90=${MPIF90:-mpif90} NDIM=3 SOLVER=hydro MPI=1 DEBUG=0 \
        NENER=0 NPSCAL=0 NMETALS=0 USE_TURB=0 RT=0 RTZ=0 CALIMA=0 INDI_STAR=0 \
        PATCH=$HERE/patch EXEC=ramses_sinkcell "$@" > build.log 2>&1) \
     || { echo "build failed, see $B/build.log"; exit 1; }
fi

R=$HERE/run_${CASE}_np${NP}
rm -rf "$R"; mkdir -p "$R"
cp "$HERE/$CASE.nml" "$R/"
$PY "$HERE/make_ic_sink.py" "$R/$CASE.nml" "$R/ic_sink_indi"
(cd "$R" && mpirun -np "$NP" "$B/ramses_sinkcell3d" "$CASE.nml" > run.log 2>&1) \
   || { echo "run failed, see $R/run.log"; exit 1; }
$PY "$HERE/analyze.py" "$R"
