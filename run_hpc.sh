#!/usr/bin/env bash
# Submit the solver stages of a case to the cluster (through hpc.sh).
#
#   bash run_hpc.sh [CASE.toml] STAGE [STAGE ...]        (without CASE.toml: the case in $CASE)
#
#   su2_init     coarse mesh, first order, back pressure ramped down ([su2] init_* in the case file)
#   su2_refine   full mesh from the coarse solution: first order, then second order (two jobs)
#   sparta       handoff, SPARTA setup, then the SPARTA run (one job)
#   all          su2_init su2_refine sparta
#
# Several stages are chained: each job starts only if the one before it succeeded, e.g.
#   bash run_hpc.sh examples/ASDEX_Cap_D2_Ar.toml su2_init su2_refine
# Follow the jobs with: bash hpc.sh status. DRY_RUN=1 prints the commands and submits nothing.
# When they are done, copy the results back with hpc.sh pull and see Analysis/README.md.
set -euo pipefail

# ==== settings ===============================================================================
# The CFL caps and iterations come from the case file: [su2] first_order_cfl_max,
# first_order_iterations, second_order_cfl_max and second_order_iterations
FIRST_ORDER=(MUSCL=NO)                           # su2_refine, first job
SECOND_ORDER=(MUSCL=YES LIMITER_ITER=1000)       # su2_refine, second job
# extra qsub options, e.g. (-l walltime=06:00:00); empty: QSUB_OPTS in hpc_remote.sh
SU2_QSUB=()
SPARTA_QSUB=()
# =============================================================================================

die() { echo "run_hpc.sh: $*" >&2; exit 1; }
usage() { sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

# ---- the case and the stages, all checked before anything is submitted ----------------------
cd "$(dirname "${BASH_SOURCE[0]}")"
if [[ ${1:-} == *.toml ]]; then CASE=$1; shift; fi
stages=($*)                 # unquoted: "su2_init su2_refine" in quotes works too
(( ${#stages[@]} )) || usage
[[ ${stages[*]} != all ]] || stages=(su2_init su2_refine sparta)
for s in "${stages[@]}"; do
    [[ $s =~ ^(su2_init|su2_refine|sparta)$ ]] || die "unknown stage '$s' (su2_init, su2_refine, sparta, or all on its own)"
done
[[ -n ${CASE:-} ]] || die "no case: export CASE=<case file>, or give it as the first argument"
[[ -f $CASE ]] || die "no case file $CASE (paths start from the repo root)"
export CASE RUNS=${RUNS:-runs}
export PY=${PY:-$([[ -x .venv/bin/python ]] && echo .venv/bin/python || echo python3)}
name=$("$PY" -c 'import sys, tomllib; print(tomllib.load(open(sys.argv[1], "rb"))["case"]["name"])' "$CASE")
coarsen=$("$PY" su2/setup.py "$CASE" --init-plan | head -1)     # [su2] init_coarsen
if [[ " ${stages[*]} " == *" su2_refine "* && $coarsen == 1 ]]; then
    die "[su2] init_coarsen is 1 in $CASE: there is no coarse solution to refine"
fi
plan=$("$PY" su2/setup.py "$CASE" --refine-plan)     # e.g. "100 30000 1000 15000"
read -r cfl1 iter1 cfl2 iter2 <<< "$plan"
FIRST_ORDER+=(CFL_MAX="$cfl1" SU2_ITER="$iter1")
SECOND_ORDER+=(CFL_MAX="$cfl2" SU2_ITER="$iter2")
echo "case $name ($CASE): ${stages[*]}"

# submit "RUN_CASE_STAGES" [VAR=value ...] -- [qsub options]: held until the previous job succeeds
job=
parts=()      # the folders the submitted stages write, for the pull command at the end
submit() {
    local log wait=()
    if [[ -n $job ]]; then wait=(-W "depend=afterok:$job"); fi
    log=$(mktemp)
    echo; echo "=== submit: $1${job:+ (after job $job)}"
    bash hpc.sh submit "$CASE" "$@" "${wait[@]}" | tee "$log" || { rm -f "$log"; die "submit failed: later stages not submitted"; }
    job=$(grep -E '^[0-9]+(\.[A-Za-z0-9._-]+)?$' "$log" | tail -1 || true)     # qsub prints the job id
    rm -f "$log"
    if [[ -z $job && ${DRY_RUN:-0} == 1 ]]; then job=JOBID; fi
    [[ -n $job ]] || die "no job id from qsub, later stages not submitted: see bash hpc.sh status"
}

for s in "${stages[@]}"; do
    case $s in
        su2_init) submit su2_init -- "${SU2_QSUB[@]}"; parts+=("su2_coarse$coarsen") ;;
        su2_refine)
            submit "su2_setup su2_refine" FROM="$coarsen" "${FIRST_ORDER[@]}" -- "${SU2_QSUB[@]}"
            submit su2_restart "${SECOND_ORDER[@]}" -- "${SU2_QSUB[@]}"; parts+=(su2) ;;
        sparta) submit "handoff sparta_setup sparta" -- "${SPARTA_QSUB[@]}"; parts+=(handoff sparta) ;;
    esac
done
echo; echo "when the jobs are done, copy the results back: bash hpc.sh pull $CASE ${parts[*]}"
