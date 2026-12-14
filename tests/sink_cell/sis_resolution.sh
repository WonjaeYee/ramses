#!/bin/bash
# SIS accretion-rate resolution study (README, "SIS accretion rate: resolution study").
#   bash sis_resolution.sh [nproc=6]
# Runs sis_collapse.nml to t = 0.25 with jeans_refine = 8, 16, 32, 64 (levelmax 11) and
# 16 (levelmax 10), in run_sisres_n<n>_l<levelmax>; needs build/ramses_sinkcell3d (run.sh builds it).
# Then:  python3 summary_plot.py <be_static run> <be_collapse run> 8:run_sisres_n8_l11 \
#            16:run_sisres_n16_l11 32:run_sisres_n32_l11 64:run_sisres_n64_l11
# Each run writes ~1-2 GB of outputs.
HERE=$(cd "$(dirname "$0")" && pwd)
NP=${1:-6}
PY=${PYTHON:-python3}
cd "$HERE"
for v in "8 11" "16 11" "32 11" "64 11" "16 10"; do
  set -- $v; nj=$1; lm=$2
  R=run_sisres_n${nj}_l${lm}; rm -rf $R; mkdir $R
  sed -e "s/^jeans_refine=20\*[0-9.]*/jeans_refine=20*${nj}.0/" -e "s/^levelmax=11/levelmax=${lm}/" \
      -e "s/^nlevelmax_sink=11/nlevelmax_sink=${lm}/" -e "s/^tend=0.4/tend=0.25/" sis_collapse.nml > $R/sis.nml
  $PY make_ic_sink.py $R/sis.nml $R/ic_sink_indi > /dev/null
  start=$(date +%s)
  (cd $R && mpirun -np $NP ../build/ramses_sinkcell3d sis.nml > run.log 2>&1)
  echo "jeans_refine=$nj levelmax=$lm exit=$? wall=$(( $(date +%s)-start ))s"
done
