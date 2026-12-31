#!/bin/bash
# SpartU2 pipeline: SU2 continuum solution -> handoff -> SPARTA DSMC.
#
# PBS:    qsub -v CASE=examples/cd_nozzle_n2.toml run_case.sh
#         qsub -v CASE=examples/cd_nozzle_n2.toml,STAGES="handoff sparta_setup sparta" run_case.sh
#         (from the repo root; the #PBS lines below are defaults: override them when submitting,
#         e.g. qsub -l select=1:ncpus=32:mpiprocs=32:mem=16gb -l walltime=04:00:00 -M <email> -m abe ...)
# Local:  CASE=examples/cd_nozzle_n2.toml STAGES="handoff sparta_setup" NP=18 bash run_case.sh
#
# Stages, run in the order listed in STAGES (default: su2_setup su2 handoff sparta_setup sparta):
#   su2_setup       mesh + su2.cfg                                  -> runs/<name>/su2/
#   su2             SU2_CFD from the initial state                  -> flow.vtu, restart_flow.dat
#   su2_restart     SU2_CFD from restart_flow.dat (old results copied to su2/archive/<n>/ first)
#   su2_refine      SU2_CFD from the solution in su2_coarse<FROM>/, interpolated onto this mesh
#                   by su2/remap_restart.py (old results archived first, as for su2_restart)
#   su2_init        initialization: coarse mesh ([su2] init_coarsen, default 4), first order,
#                   from rest at the first of [su2] init_back_pres_pa, then a restart at each
#                   lower pressure down to back_pres_pa, each step archived; then su2_refine
#   handoff         convergence check of the SU2 solution (stops here if it fails), then
#                   coupling plane + inflow.sparta from flow.vtu    -> runs/<name>/handoff/
#   sparta_setup    grid + in.sparta + in.continue                  -> runs/<name>/sparta/
#   sparta          SPARTA from an empty box (hold, grid adaptation, averaged run)
#   sparta_restart  continue SPARTA from the newest restart file up to step TARGET
#
# Settings (environment variables, or qsub -v NAME=value,...):
#   CASE      case file (required)
#   STAGES    stages to run, space separated
#   NP        MPI ranks (default: $NCPUS from PBS Pro, else lines in $PBS_NODEFILE, else nproc)
#   MPIRUN    launcher (default: "mpirun -np $NP")
#   COARSEN   N: su2_setup builds, and the su2 stages run, an N-times coarser mesh in
#             runs/<name>/su2_coarse<N>/ (default 1: the full mesh in su2/)
#   FROM      N for su2_refine: start from runs/<name>/su2_coarse<N>/restart_flow.dat
#   MESH      keep: su2_init uses the mesh and su2.cfg already in su2_coarse<N>/ instead of
#             meshing (a cluster without gmsh: make them with COARSEN=N STAGES=su2_setup)
#   SU2_ITER  ITER for su2 / su2_restart / su2_refine (default: keep the value in su2.cfg)
#   BACK_PRES outlet back pressure [Pa] for su2 / su2_restart (default: keep the value in su2.cfg),
#             e.g. step it down over several su2_restart runs to converge a low back pressure
#   CFL_MAX   largest adaptive CFL for su2 / su2_restart / su2_refine (default: keep su2.cfg's,
#             [su2] second_order_cfl_max from setup); lower it (e.g. 20) when a back-pressure step makes SU2 diverge
#   MUSCL     YES / NO: second / first order for the su2 stages (default: keep su2.cfg's, YES from setup)
#   SCHEME    convective scheme, e.g. ROE, HLLC, SLAU2 (default: keep su2.cfg's, [su2] scheme from setup)
#   LIMITER   slope limiter, e.g. VENKATAKRISHNAN, BARTH_JESPERSEN (default: keep su2.cfg's)
#   LIMITER_ITER  freeze the limiter after this many iterations of the run (default: keep su2.cfg's)
#   FORCE     1: hand off even if the SU2 convergence check fails (handoff/convergence.py)
#   TARGET    last step for sparta_restart (default: newest restart step + [sparta] run_steps)
#   RESTART   restart file for sparta_restart, e.g. restart.b.sparta (default: the newest)
#   RUNS      runs directory (default: runs)
#   PY, SU2_CFD, SPARTA   executables (default: python3, SU2_CFD, spa_mpi)
#   JOB_ENV   bash file of settings sourced after ENV_FILE (hpc.sh submit writes one per job)
#   ENV_FILE  bash file sourced first, e.g. module loads and a Python venv on a cluster
#             (default: hpc_env.sh in the repo root, if it exists; see hpc_env.sh.example)
#
# Each stage stops the script on failure. Solver output: su2/su2.log (also shown on screen when
# run from a terminal; otherwise follow it with tail -f), sparta/log.sparta
# (a continuation writes sparta/log.<from>-<to>.sparta). Memory: check the particle
# estimate in sparta/setup.log against the memory you request from PBS.

#PBS -N spartu2
#PBS -l select=1:ncpus=16:mpiprocs=16:mem=32gb
#PBS -l walltime=12:00:00
#PBS -j oe
# PBS Pro syntax (e.g. UNSW Katana). Torque uses instead:  #PBS -l nodes=1:ppn=16

set -euo pipefail
cd "${PBS_O_WORKDIR:-$PWD}"

ENV_FILE=${ENV_FILE:-hpc_env.sh}
if [[ -f $ENV_FILE ]]; then
    set +u; source "$ENV_FILE"; set -u   # module scripts often use unset variables
    echo "sourced $ENV_FILE"
fi
# hpc.sh submit: the job's settings (CASE, RUNS, STAGES, ...) come in a file, not as qsub -v values
if [[ -n ${JOB_ENV:-} ]]; then
    source "$JOB_ENV"
    echo "settings from $JOB_ENV:"; grep '^export' "$JOB_ENV"
fi

: "${CASE:?set CASE to a case file, e.g. CASE=examples/cd_nozzle_n2.toml}"
STAGES=${STAGES:-"su2_setup su2 handoff sparta_setup sparta"}
if [[ -z ${NP:-} ]]; then
    if [[ -n ${NCPUS:-} ]]; then NP=$NCPUS
    elif [[ -n ${PBS_NODEFILE:-} ]]; then NP=$(wc -l < "$PBS_NODEFILE")
    else NP=$(nproc); fi
fi
MPIRUN=${MPIRUN:-"mpirun -np $NP"}
RUNS=${RUNS:-runs}
PY=${PY:-python3}
SU2_CFD=${SU2_CFD:-SU2_CFD}
SPARTA=${SPARTA:-spa_mpi}
# what this run uses, at the top of the log (a job's log shows what hpc_env.sh gave it)
echo "runs: $RUNS | $MPIRUN | SPARTA: $(command -v "$SPARTA" || echo "$SPARTA (not found)") |" \
     "SU2: $(command -v "$SU2_CFD" || echo "$SU2_CFD (not found)") | Python: $(command -v "$PY" || echo "$PY (not found)")"

# case_value SECTION KEY DEFAULT: a value from the case file
case_value() {
    "$PY" -c 'import sys, tomllib
c = tomllib.load(open(sys.argv[1], "rb"))
print(c.get(sys.argv[2], {}).get(sys.argv[3], sys.argv[4]))' "$CASE" "$1" "$2" "$3"
}
NAME=$(case_value case name "")
COARSEN_SET=${COARSEN:-}  # su2_init uses [su2] init_coarsen unless COARSEN is given
COARSEN=${COARSEN:-1}
su2_dir() { if [[ $1 == 1 ]]; then echo "$RUNS/$NAME/su2"; else echo "$RUNS/$NAME/su2_coarse$1"; fi; }
SU2_DIR=$(su2_dir "$COARSEN")
SPA_DIR=$RUNS/$NAME/sparta

# su2_cfg DIR KEY VALUE: set "KEY= VALUE" in DIR/su2.cfg (appended if an older su2.cfg lacks KEY)
su2_cfg() {
    if grep -q "^$2=" "$1/su2.cfg"; then sed -i "s/^$2=.*/$2= $3/" "$1/su2.cfg"
    else echo "$2= $3" >> "$1/su2.cfg"; fi
}

# su2_archive DIR: copy the current results to DIR/archive/<n>/ (nothing to do before a first run)
su2_archive() {
    local d=$1 n=1 f
    [[ -f $d/restart_flow.dat ]] || return 0
    while [[ -d $d/archive/$n ]]; do n=$((n + 1)); done
    mkdir -p "$d/archive/$n"
    for f in flow.vtu history.csv su2.log restart_flow.dat su2.cfg; do
        if [[ -f $d/$f ]]; then cp -p "$d/$f" "$d/archive/$n/"; fi
    done
    echo "archived the previous results to $d/archive/$n/"
}

# su2_solve DIR RESTART BACK_PRES CFL_MAX ITER MUSCL SCHEME LIMITER LIMITER_ITER: run SU2_CFD in DIR
# from rest (RESTART=NO) or from DIR/restart_flow.dat (YES); empty settings keep su2.cfg's values.
su2_solve() {
    local d=$1
    su2_cfg "$d" RESTART_SOL "$2"
    if [[ -n $3 ]]; then  # outlet BC; FREESTREAM_PRESSURE only sets the initial state
        su2_cfg "$d" MARKER_OUTLET "( outlet, $3 )"
        su2_cfg "$d" FREESTREAM_PRESSURE "$3"
    fi
    if [[ -n $4 ]]; then su2_cfg "$d" CFL_ADAPT_PARAM "( 0.5, 1.2, 0.5, $4 )"; fi
    if [[ -n $5 ]]; then su2_cfg "$d" ITER "$5"; fi
    if [[ -n $6 ]]; then su2_cfg "$d" MUSCL_FLOW "$6"; fi
    if [[ -n $7 ]]; then su2_cfg "$d" CONV_NUM_METHOD_FLOW "$7"; fi
    if [[ -n ${8:-} ]]; then su2_cfg "$d" SLOPE_LIMITER_FLOW "$8"; fi
    if [[ -n ${9:-} ]]; then su2_cfg "$d" LIMITER_ITER "$9"; fi
    grep -E '^(SOLVER|RESTART_SOL|ITER|MARKER_OUTLET|CFL_ADAPT_PARAM|MUSCL_FLOW|CONV_NUM_METHOD_FLOW|SLOPE_LIMITER_FLOW|LIMITER_ITER)=' "$d/su2.cfg"
    if [[ -t 1 ]]; then  # interactive: show SU2's screen output too (pipefail keeps its exit code)
        (cd "$d" && $MPIRUN "$SU2_CFD" su2.cfg 2>&1 | tee su2.log)
    else
        (cd "$d" && $MPIRUN "$SU2_CFD" su2.cfg > su2.log 2>&1)
    fi
}

for stage in $STAGES; do
    echo "=== $stage: case $NAME, $NP ranks, $(date '+%F %T') ==="
    case $stage in
        su2_setup)
            "$PY" su2/setup.py "$CASE" --runs "$RUNS" --coarsen "$COARSEN" ;;
        su2 | su2_restart | su2_refine)
            if [[ $stage == su2_refine ]]; then
                : "${FROM:?set FROM=N to start from runs/<name>/su2_coarse<N>/}"
                src=$RUNS/$NAME/su2_coarse$FROM/restart_flow.dat
                [[ -f $src ]] || { echo "ERROR: no $src" >&2; exit 1; }
            elif [[ $stage == su2_restart ]]; then
                [[ -f $SU2_DIR/restart_flow.dat ]] || { echo "ERROR: no $SU2_DIR/restart_flow.dat" >&2; exit 1; }
            fi
            su2_archive "$SU2_DIR"
            if [[ $stage == su2_refine ]]; then
                "$PY" su2/remap_restart.py "$src" "$SU2_DIR/mesh.su2" -o "$SU2_DIR/restart_flow.dat"
            fi
            su2_solve "$SU2_DIR" "$([[ $stage == su2 ]] && echo NO || echo YES)" "${BACK_PRES:-}" \
                "${CFL_MAX:-}" "${SU2_ITER:-}" "${MUSCL:-}" "${SCHEME:-}" "${LIMITER:-}" "${LIMITER_ITER:-}" ;;
        su2_init)
            # first-order pressure ramp on a coarse mesh, from rest down to back_pres_pa ([su2] init_*)
            plan=$("$PY" su2/setup.py "$CASE" --init-plan)
            ic=${COARSEN_SET:-$(head -1 <<< "$plan")}
            idir=$(su2_dir "$ic")
            su2_archive "$idir"
            if [[ ${MESH:-} == keep ]]; then  # e.g. on a cluster without gmsh: the mesh made on your PC
                [[ -f $idir/mesh.su2 && -f $idir/su2.cfg ]] || { echo "ERROR: MESH=keep needs $idir/mesh.su2" \
                    "and su2.cfg: make them with COARSEN=$ic STAGES=su2_setup and copy them there" >&2; exit 1; }
                echo "MESH=keep: using the mesh and su2.cfg in $idir"
            else
                "$PY" su2/setup.py "$CASE" --runs "$RUNS" --coarsen "$ic"
            fi
            restart=NO
            # the steps come in on fd 3: mpirun reads stdin and would swallow them
            while read -r p cfl it <&3; do
                echo "--- su2_init: back pressure $p Pa, CFL <= $cfl, $it iterations, first order ($idir)"
                if [[ $restart == YES ]]; then su2_archive "$idir"; fi
                su2_solve "$idir" "$restart" "$p" "$cfl" "$it" NO "${SCHEME:-}"
                restart=YES
            done 3< <(tail -n +2 <<< "$plan")
            echo "su2_init done: first-order solution at the final back pressure in $idir"
            if [[ $ic != 1 ]]; then
                echo "next, the full mesh from it: FROM=$ic MUSCL=NO STAGES=\"su2_setup su2_refine\" bash run_case.sh"
            fi ;;
        handoff)
            force=()
            if [[ ${FORCE:-0} == 1 ]]; then force=(--force); fi
            "$PY" handoff/handoff.py "$CASE" --runs "$RUNS" "${force[@]}" ;;
        sparta_setup)
            "$PY" sparta/setup.py "$CASE" --runs "$RUNS" ;;
        sparta)
            (cd "$SPA_DIR" && $MPIRUN "$SPARTA" -in in.sparta -screen none) ;;
        sparta_restart)
            # the newest file: restart.a/b.sparta (overwritten in turn) or restart.<step>.sparta
            rfile=${RESTART:-$(cd "$SPA_DIR" && ls -t restart.*.sparta 2>/dev/null | head -1 || true)}
            [[ -n $rfile && -f $SPA_DIR/$rfile ]] || { echo "ERROR: no restart file ${rfile:-restart.*.sparta} in $SPA_DIR" >&2; exit 1; }
            step=${rfile#restart.}; step=${step%.sparta}
            if [[ ! $step =~ ^[0-9]+$ ]]; then  # not in the name: SPARTA reads it from the file
                step=$(cd "$SPA_DIR" && printf 'read_restart %s\nvariable s equal step\nprint "restart_step $s"\n' "$rfile" \
                       | $MPIRUN "$SPARTA" -log none | sed -n 's/^restart_step \([0-9]*\).*/\1/p' || true)
                [[ -n $step ]] || { echo "ERROR: can't read $SPA_DIR/$rfile (cut off while writing?): set RESTART to another restart file" >&2; exit 1; }
            fi
            target=${TARGET:-$((step + $(case_value sparta run_steps 1000)))}
            echo "continuing from $rfile (step $step) up to step $target"
            (cd "$SPA_DIR" && $MPIRUN "$SPARTA" -in in.continue -var target "$target" -var restart "$rfile" \
                -var seed $((10007 + step)) -log "log.$step-$target.sparta" -screen none) ;;
        *)
            echo "ERROR: unknown stage '$stage'" >&2; exit 1 ;;
    esac
done
echo "=== done $(date '+%F %T') ==="
