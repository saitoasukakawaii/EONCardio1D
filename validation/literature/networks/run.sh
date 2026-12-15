#!/usr/bin/env bash
# Usage: bash run.sh TASK DATA_DIR AUTHOR_DIR BUILD_DIR NEW_OUTPUT
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
task=$1
data=$2
input=$3
build=$4
out=$5
b6="$input/Benchmark6_ADAN56.zip"
conf="$input/pwdb_model_configs.csv"
pw="$input/PWs_csv.zip"
native="$build/literature-published-network"
case "$task" in
  b6-2|b6-5|b6-10)
    python3 "$here/b6.py" "$b6" "$native" "$out" --mm "${task#b6-}" ;;
  verify)
    python3 "$here/verify.py" "$data" "$b6" "$conf" ;;
  adan86|adan218|pwdb|reymond|adan4041)
    mkdir "$out"
    options=()
    cmp=()
    if [ "$task" = pwdb ]; then
      options=(--configs "$conf" --waves "$pw" --subject "${SUBJECT:-1}")
      cmp=(--waves "$pw")
    fi
    scenario="$out/case"
    python3 "$here/cases.py" "$data" "$task" "$scenario" "$b6" "${options[@]}"
    if [ "$task" = adan4041 ]; then
      python3 "$here/pulse.py" "$scenario" "$out/startup"
      scenario="$out/startup"
    fi
    "$native" "$scenario/case.yaml" "$out/raw" >"$out/solver.log" 2>&1
    python3 "$here/diagnose.py" "$scenario" "$out/raw" "$out/comparison.json" "${cmp[@]}" ;;
  cohort)
    python3 "$here/cohort.py" "$data/PWDB" "$conf" "$build/literature-resistance" "$out" ;;
  liu)
    python3 "$here/liu.py" "$input" "$build/literature-resistance" "$out" ;;
  closed)
    python3 "$here/closed.py" "$data/ADAVN2023" "$build/literature-heart" "$out" --steps "${STEPS:-2400}" ;;
  pmr86|pmr218)
    python3 "$here/pmr.py" "$data/PMR" "${task#pmr}" "$out" ;;
  pmr86fix)
    python3 "$here/pmr.py" "$data/PMR" 86 "$out" --restore-lv ;;
  *) echo "Unknown case $task" >&2; exit 2 ;;
esac
