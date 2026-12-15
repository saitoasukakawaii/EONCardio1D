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
      cmp=(--waves "$pw" --onsets "$input/pwdb_onset_times.csv")
    fi
    scenario="$out/case"
    python3 "$here/cases.py" "$data" "$task" "$scenario" "$b6" --cycles "${CYCLES:-12}" "${options[@]}"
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
  mynard396)
    python3 "$here/mynard_tables.py" "$input" "$build/literature-resistance" "$out" ;;
  blanco15|blanco23)
    mkdir "$out"
    python3 "$here/cases.py" "$data" adan4041 "$out/case" "$b6"
    opt=()
    if [ "$task" = blanco15 ]; then opt+=(--legacy); fi
    python3 "$here/blanco.py" "$data" "$out/case" "$build/literature-transmission" \
      "$input/tbme-Blanco-2364522-mm.zip" "$out/result" --divisions "${DIVISIONS:-16}" \
      --harmonics "${HARMONICS:-64}" "${opt[@]}" ;;
  closed|devices)
    opt=()
    if [ "$task" = devices ]; then opt+=(--detailed); fi
    if [ "${FILL:-0}" = 1 ]; then opt+=(--fill); fi
    if [ -n "${HEART_CONFIG:-}" ]; then opt+=(--heart-config "$HEART_CONFIG"); fi
    python3 "$here/closed.py" "$data/ADAVN2023" "$build/literature-heart" "$out" --steps "${STEPS:-2400}" --beats "${BEATS:-16}" "${opt[@]}" ;;
  periodic4041|periodic86|periodic86fix|periodic218)
    mkdir "$out"
    num=${task#periodic}
    python3 "$here/cases.py" "$data" "adan${num%fix}" "$out/case" "$b6"
    opt=()
    if [ "$num" != 4041 ]; then
      python3 -c 'import json,sys,pathlib; d=json.loads((pathlib.Path(sys.argv[1])/"stats.json").read_text()); sys.exit(bool(d["restored_lv"]) != (sys.argv[2]=="86fix"))' "${PMR_TRACE:?supply PMR_TRACE}" "$num"
      opt+=(--pmr "${PMR_TRACE:?supply pmr86, pmr86fix or pmr218 output directory}")
    fi
    python3 "$here/periodic.py" "$data" "$out/case" "$build/literature-transmission" "$out/result" \
      --divisions "${DIVISIONS:-8}" --harmonics "${HARMONICS:-40}" "${opt[@]}" ;;
  selftest)
    python3 "$here/check_extensions.py" "$build/literature-transmission" ;;
  pmr86adv)
    python3 "$here/pmr.py" "$data/PMR" 86-Tapered-ADV "$out" ;;
  compare86adv|compare218)
    key=86
    if [ "$task" = compare218 ]; then key=218; fi
    python3 "$here/pmr_compare.py" "$data" "${PMR_TRACE:?supply corresponding PMR output}" \
      "$build/literature-transmission" "$out" --key "$key" --harmonics "${HARMONICS:-192}" --divisions "${DIVISIONS:-32}" ;;
  fv86adv|fv218)
    mkdir "$out"
    key=86
    if [ "$task" = fv218 ]; then key=218; fi
    opt=()
    if [ "${ZERO_POUT:-0}" = 1 ]; then opt+=(--zero); fi
    if [ "${MATCH_COMPLIANCE:-0}" = 1 ]; then opt+=(--compliant); fi
    python3 "$here/pmr_network.py" "$data" "${PMR_TRACE:?supply corresponding PMR output}" "$out/case" \
      --key "$key" --dx "${DX:-0.01}" --cycles "${CYCLES:-10}" "${opt[@]}"
    "$native" "$out/case/case.yaml" "$out/raw" >"$out/solver.log" 2>&1
    python3 "$here/pmr_fv.py" "$data" "$PMR_TRACE" "$out/case" "$out/raw" "$out/result" --key "$key" ;;
  pmr86|pmr218)
    python3 "$here/pmr.py" "$data/PMR" "${task#pmr}" "$out" ;;
  pmr86fix)
    python3 "$here/pmr.py" "$data/PMR" 86 "$out" --restore-lv ;;
  *) echo "Unknown case $task" >&2; exit 2 ;;
esac
