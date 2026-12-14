#!/bin/bash
# run_guarded.sh <run dir> <np> <exe> <namelist> : run, killing it if free disk drops below 8 GiB
d=$1; np=$2; exe=$3; nml=$4
cd "$d" || exit 1
mpirun -np "$np" "$exe" "$nml" > run.log 2>&1 &
pid=$!
while kill -0 $pid 2>/dev/null; do
  free_kb=$(df -k /Users | awk 'NR==2{print $4}')
  if [ "$free_kb" -lt $((8*1024*1024)) ]; then
    echo "DISK GUARD: free space $((free_kb/1024)) MiB < 8 GiB, stopping $d" | tee -a run.log
    kill $pid; sleep 5; pkill -f "$exe $nml"; break
  fi
  sleep 20
done
wait $pid; echo "exit=$? free=$(df -h /Users | awk 'NR==2{print $4}')"
