#!/bin/bash
# Run SpartU2's solver stages on a PBS cluster from your PC: set up locally, push the run folder to
# the cluster, submit run_case.sh there, pull the results back, check them, go on.
#
#   bash hpc.sh check                                   cluster reachable, same code there as here
#   bash hpc.sh push   CASE PART...                     copy runs/<name>/PART to the cluster
#   bash hpc.sh submit CASE "STAGES" [VAR=value ...] [-- qsub options]
#   bash hpc.sh status                                  your jobs in the queue
#   bash hpc.sh log    CASE PART [lines]                the end of PART's solver log on the cluster
#   bash hpc.sh pull   CASE PART... [--all]             copy results back (see below)
#
# PART: su2, su2_coarse<N>, handoff or sparta. Examples (CASE=examples/ASDEX_Cap_D2_Ar.toml):
#   STAGES=sparta_setup bash run_case.sh               # set up here
#   bash hpc.sh push $CASE sparta
#   bash hpc.sh submit $CASE sparta -- -l walltime=06:00:00
#   bash hpc.sh pull $CASE sparta
#   bash hpc.sh submit $CASE su2_restart MUSCL=YES CFL_MAX=20 SU2_ITER=40000
#
# submit always sends the case file along (the cluster's copy of the repo may not have your latest
# edits to it), with the job's settings in job.<time>.env beside it (a record of each submission),
# and runs run_case.sh in the cluster's repo with RUNS set to REMOTE_RUNS; the
# cluster's hpc_env.sh loads the modules and solvers. pull skips SPARTA restart files and hold
# images (GBs) unless --all is given. push and pull never overwrite a file that is newer on the
# other side (rsync --update). Commands are printed before they run; DRY_RUN=1 only prints.

set -euo pipefail
cd "$(dirname "$0")"

# ==== your cluster ===========================================================================
# Fill these in here, or (to keep them out of git) in hpc_remote.sh next to this script, which
# git ignores and which is read last:
REMOTE=""                     # ssh address, e.g. z1234567@katana.example.edu
REMOTE_REPO=""                # SpartU2 on the cluster, e.g. /srv/scratch/z1234567/SpartU2
REMOTE_RUNS=""                # run folders on the cluster, e.g. /srv/scratch/z1234567/SpartU2_runs
QSUB_OPTS="-l select=1:ncpus=32:mpiprocs=32:mem=16gb -l walltime=12:00:00"   # default resources
MAIL=""                       # e-mail for job abort/begin/end messages (optional)
HPC_REMOTE=${HPC_REMOTE:-hpc_remote.sh}   # the file with your values
if [[ -f $HPC_REMOTE ]]; then source "$HPC_REMOTE"; fi
# =============================================================================================

RUNS=${RUNS:-runs}
PY=${PY:-$([[ -x .venv/bin/python ]] && echo .venv/bin/python || echo python3)}
# one ssh login, reused by the commands that follow it for 10 minutes
SSH_OPTS=(-o ControlMaster=auto -o "ControlPath=$HOME/.ssh/cm-%r@%h:%p" -o ControlPersist=10m)

die() { echo "hpc.sh: $*" >&2; exit 1; }
run() {  # print a command, then run it (unless DRY_RUN=1)
    printf '+'; printf ' %q' "$@"; echo
    if [[ ${DRY_RUN:-0} != 1 ]]; then "$@"; fi
}
remote() { run ssh "${SSH_OPTS[@]}" "$REMOTE" "$1"; }   # one command line, run on the cluster
need_config() {
    [[ -n $REMOTE && -n $REMOTE_REPO && -n $REMOTE_RUNS ]] ||
        die "set REMOTE, REMOTE_REPO and REMOTE_RUNS at the top of hpc.sh or in hpc_remote.sh"
}
case_name() {
    [[ -f $1 ]] || die "no case file $1"
    "$PY" -c 'import sys, tomllib; print(tomllib.load(open(sys.argv[1], "rb"))["case"]["name"])' "$1"
}
check_part() {
    [[ $1 =~ ^(su2|su2_coarse[0-9]+|handoff|sparta)$ ]] || die "unknown PART '$1' (su2, su2_coarse<N>, handoff, sparta)"
}

usage() { sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

cmd=${1:-}; shift || true
case $cmd in
    check)
        need_config
        here=$(git rev-parse --short HEAD)
        echo "this repo: $here$([[ -n $(git status --porcelain -- '*.py' '*.sh') ]] && echo ', with uncommitted changes to code')"
        remote "cd $(printf %q "$REMOTE_REPO") && echo \"cluster repo: \$(git rev-parse --short HEAD)\" && \
{ [[ -f hpc_env.sh ]] || { echo 'ERROR: no hpc_env.sh there: cp hpc_env.sh.example hpc_env.sh, then check it'; false; }; } && \
source ./hpc_env.sh > /dev/null && echo \"SPARTA: \$SPARTA\" && echo \"SU2_CFD: \${SU2_CFD:-SU2_CFD on PATH}\" && \
command -v python3 && \
{ python3 -c 'import numpy, scipy' 2> /dev/null && echo 'numpy, scipy: OK' || \
echo 'WARNING: no numpy/scipy (su2_init, su2_refine, handoff): pip install -r requirements-cluster.txt'; } && \
{ v=\$(gmsh --version 2>&1) && echo \"gmsh: \$v\" || \
echo \"WARNING: gmsh does not run (\${v:0:200}); su2_setup/su2_init need it, or MESH=keep\"; } && \
ls -d $(printf %q "$REMOTE_RUNS")"
        echo "gmsh here: $(gmsh --version 2>&1 || echo none) (the same version on both sides makes the same mesh)"
        echo "the runs need the same run_case.sh on both sides: if the commits differ, push here and git pull there" ;;

    push)
        need_config
        (( $# >= 2 )) || usage 1
        name=$(case_name "$1"); shift
        dirs=""
        for part in "$@"; do
            check_part "$part"
            [[ -d $RUNS/$name/$part ]] || die "no $RUNS/$name/$part here"
            dirs+=" $(printf %q "$REMOTE_RUNS/$name/$part")"
        done
        remote "mkdir -p$dirs"   # (rsync's --mkpath needs rsync >= 3.2.3 on both sides)
        for part in "$@"; do
            run rsync -a --update --info=stats1 -e "ssh ${SSH_OPTS[*]}" \
                "$RUNS/$name/$part/" "$REMOTE:$REMOTE_RUNS/$name/$part/"
        done ;;

    submit)
        need_config
        (( $# >= 2 )) || usage 1
        case_file=$1; stages=$2; shift 2
        name=$(case_name "$case_file")
        vars=() qsub_extra=()
        while (( $# )); do
            if [[ $1 == -- ]]; then shift; qsub_extra=("$@"); break; fi
            [[ $1 == *=* ]] || die "expected VAR=value, got '$1' (qsub options go after --)"
            vars+=("$1"); shift
        done
        [[ $REMOTE_RUNS != *[[:space:],]* ]] || die "REMOTE_RUNS can't contain spaces or commas (qsub -v)"
        # the case file travels with the job, into the case's run folder on the cluster, and so do
        # the job's settings, in job.<time>.env, which run_case.sh sources: qsub -v can't carry a
        # value with spaces (STAGES="su2_init su2_refine") or commas
        remote_dir=$REMOTE_RUNS/$name
        job_env=job.$(date +%Y%m%d-%H%M%S).$$.env   # + PID: submits in the same second get their own file
        tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
        {
            echo "# hpc.sh submit, $(date '+%F %T'): settings for run_case.sh"
            printf 'export CASE=%q RUNS=%q STAGES=%q\n' "$remote_dir/$(basename "$case_file")" "$REMOTE_RUNS" "$stages"
            for kv in "${vars[@]}"; do
                [[ ${kv%%=*} =~ ^[A-Za-z_][A-Za-z0-9_]*$ ]] || die "bad variable name in '$kv'"
                printf 'export %s=%q\n' "${kv%%=*}" "${kv#*=}"
            done
        } > "$tmp/$job_env"
        cp -p "$case_file" "$tmp/"
        cat "$tmp/$job_env"
        remote "mkdir -p $(printf %q "$remote_dir")"
        run rsync -a -e "ssh ${SSH_OPTS[*]}" "$tmp/$(basename "$case_file")" "$tmp/$job_env" "$REMOTE:$remote_dir/"
        q=(qsub -N "${name:0:15}" $QSUB_OPTS)
        if [[ -n $MAIL ]]; then q+=(-M "$MAIL" -m abe); fi
        q+=("${qsub_extra[@]}" -v "JOB_ENV=$remote_dir/$job_env" run_case.sh)
        remote "cd $(printf %q "$REMOTE_REPO") && $(printf '%q ' "${q[@]}")"
        echo "job log: $REMOTE_REPO/${name:0:15}.o<jobid>; follow with: bash hpc.sh status / bash hpc.sh log $case_file <part>" ;;

    status)
        need_config
        remote 'qstat -u $USER' ;;

    log)
        need_config
        (( $# >= 2 )) || usage 1
        name=$(case_name "$1"); part=$2; lines=${3:-30}
        check_part "$part"
        d=$(printf %q "$REMOTE_RUNS/$name/$part")
        if [[ $part == sparta ]]; then
            remote "cd $d && tail -n $lines \$(ls -t log*.sparta | head -1)"
        else
            remote "cd $d && tail -n $lines su2.log"
        fi ;;

    pull)
        need_config
        (( $# >= 2 )) || usage 1
        name=$(case_name "$1"); shift
        all=0 parts=()
        for a in "$@"; do if [[ $a == --all ]]; then all=1; else check_part "$a"; parts+=("$a"); fi; done
        for part in "${parts[@]}"; do
            skip=()
            if [[ $part == sparta && $all == 0 ]]; then
                skip=(--exclude 'restart.*.sparta' --exclude 'image.*.ppm')
            fi
            run mkdir -p "$RUNS/$name/$part"
            run rsync -a --update --info=stats1 -e "ssh ${SSH_OPTS[*]}" "${skip[@]}" \
                "$REMOTE:$REMOTE_RUNS/$name/$part/" "$RUNS/$name/$part/"
        done ;;

    ""|-h|--help|help) usage ;;
    *) die "unknown command '$cmd' (check, push, submit, status, log, pull)" ;;
esac
