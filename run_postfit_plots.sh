#!/usr/bin/env bash
#
# Batch-run makePostFitPlots.C over all eras, pt bins, working points, and categories.
#
# The workdir passed to the macro has the era embedded in it, e.g.
#   /eos/user/z/zima/ak15_jmsr/goodCuts-2016preVFP/templates1D
# so it is rebuilt per-era below via the BASE/goodCuts-<era>/templates1D pattern.
#
# Usage:
#   ./run_postfit_plots.sh                 # run everything
#   DRYRUN=1 ./run_postfit_plots.sh        # print the commands without running them
#   ./run_postfit_plots.sh 2017 2018       # restrict to the given eras
#
# Env overrides:
#   MACRO   path to the macro       (default: makePostFitPlots.C)
#   SAMPLE  sample name             (default: tt1l)
#   BASE    base of the workdir     (default: /eos/user/z/zima/ak15_jmsr)

set -u

MACRO="${MACRO:-makePostFitPlots.C}"
SAMPLE="${SAMPLE:-tt1l}"
BASE="${BASE:-/eos/user/z/zima/ak15_jmsr}"

ALL_ERAS=(2016preVFP 2016postVFP 2017 2018 2022preEE 2022postEE 2023preBPix 2023postBPix)
PTBINS=(pt200to800 pt200to300 pt300to400 pt400to800)
CATEGORIES=(pass fail)

# Working points as "min max" pairs.
WPS=(
  "0.7 1.00"
  "0.8 1.00"
  "0.923 1.00"
)

# Eras to run: command-line args if given, otherwise all of them.
if [[ $# -gt 0 ]]; then
  ERAS=("$@")
else
  ERAS=("${ALL_ERAS[@]}")
fi

logdir="postfit_logs"
mkdir -p "$logdir"

n_ok=0
n_fail=0
n_total=0
failed_runs=()

for era in "${ERAS[@]}"; do
  workdir="${BASE}/goodCuts-${era}/templates1D"
  for pt in "${PTBINS[@]}"; do
    for wp in "${WPS[@]}"; do
      read -r wpmin wpmax <<< "$wp"
      for cat in "${CATEGORIES[@]}"; do
        n_total=$((n_total + 1))
        tag="${era}_${pt}_${wpmin}to${wpmax}_${cat}"
        cmd="makePostFitPlots.C(\"${era}\", \"${SAMPLE}\", \"${wpmin}\", \"${wpmax}\", \"${pt}\", \"${cat}\", \"${workdir}\")"

        echo "[$(date +%H:%M:%S)] ${tag}"
        echo "    root -l -b -q '${MACRO}(...)'  ->  ${cmd}"

        if [[ "${DRYRUN:-0}" == "1" ]]; then
          continue
        fi

        if root -l -b -q "${MACRO}"'('"\"${era}\", \"${SAMPLE}\", \"${wpmin}\", \"${wpmax}\", \"${pt}\", \"${cat}\", \"${workdir}\""')' \
             > "${logdir}/${tag}.log" 2>&1; then
          n_ok=$((n_ok + 1))
        else
          n_fail=$((n_fail + 1))
          failed_runs+=("${tag}")
          echo "    FAILED (see ${logdir}/${tag}.log)"
        fi
      done
    done
  done
done

echo
echo "======================================================"
echo "Total: ${n_total}   OK: ${n_ok}   Failed: ${n_fail}"
if [[ ${#failed_runs[@]} -gt 0 ]]; then
  echo "Failed runs:"
  for f in "${failed_runs[@]}"; do echo "  - ${f}"; done
fi
echo "======================================================"
