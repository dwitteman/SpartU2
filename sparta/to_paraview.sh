#!/usr/bin/env bash
# Convert a SPARTA run's output to ParaView with SPARTA's own tools/paraview converters.
#
#   bash sparta/to_paraview.sh [runs/<name>/sparta] [DUMP ...]
#
# Without a directory it converts the run of the case file in $CASE: $RUNS/<name>/sparta.
#
# Writes into runs/<name>/sparta/paraview/ (replacing what is there):
#   flow.pvd + flow/             open this one: every flow.<step>.dump on the final (adapted) grid,
#                                one time step each. Each cell has its own corners carrying its
#                                values as point data (sparta/paraview_points.py), which ParaView
#                                draws correctly with any OpenGL, including WSL's software renderer.
#                                Trimmed to the gas: cells inside the nozzle body (and inside a
#                                coupling arc) are left out, and cells the wall crosses end at it
#   flow_cells.pvd + flow_cells/ grid2paraview.py's own output: the same values as cell data on
#                                the grid with shared corners. Use it for contours (Cell Data to
#                                Point Data first); it only draws correctly with GPU OpenGL.
#                                Not trimmed: SPARTA's whole grid
#   flow_mean.pvd + flow_mean/   the mean of the dumps, from step MEAN_FROM on (default: all of
#                                them), as one data set; flow_cells_mean.pvd is its cell-data version
#   nozzle.pvd + nozzle/         the nozzle wall and faceplate outline (when the run has nozzle.surf)
# Open flow.pvd, flow_mean.pvd and nozzle.pvd in ParaView. Pass DUMP files (names in the run
# directory) to convert only those.
#
# Arrays (sparta/paraview_dumps.py, on temporary copies of the dumps; the dumps are not changed):
# physical names from flow_columns.txt, which sparta/setup.py writes next to the dumps
# (number_density [1/m3], mass_density [kg/m3], axial_velocity, radial_velocity [m/s],
# temperature [K], ...), plus pressure [Pa] = n k T and mach_number from the translational
# temperature. The mean pools the dumps as one long averaging window: velocities are
# mass-weighted, and temperatures are taken about the pooled mean velocity, which corrects the
# low reading of a single dump in cells with few independent particles. Every dump counts
# equally, so set MEAN_FROM to leave out dumps that average a different number of steps or come
# before the flow settled. Without flow_columns.txt (a run set up before it existed) SPARTA's
# names stay (f_avg[1] ...), and there is no pressure, Mach number or mean.
#
# The grid: grid2paraview.py needs the grid the dumps are on, in read_grid format. Runs set up
# by sparta/setup.py write it as grid_final.sparta at the end of in.sparta / in.continue. If it
# is missing (an older run, or one still going), it is recovered from the newest restart file
# with a zero-step serial SPARTA run (read_restart + write_grid).
#
# Environment (defaults in brackets):
#   CASE           case file, when no run directory is given
#   RUNS           runs directory, used with CASE [runs]
#   PY             Python 3.11+, to read CASE [python3]
#   PVPYTHON       ParaView's Python, which the converters need [pvpython]
#   SPARTA_TOOLS   SPARTA's tools/paraview directory [found from the SPARTA binary]
#   SPA_SERIAL     serial SPARTA, for the grid recovery [spa_serial next to $SPARTA, or on PATH]
#   SPARTA         as in run_case.sh [spa_mpi]
#   MEAN_FROM      first step in flow_mean [the first dump converted]
set -euo pipefail

if [[ ${1:-} == -h || ${1:-} == --help || ( ! -d ${1:-} && -z ${CASE:-} ) ]]; then
    sed -n '2,6p' "$0" | sed 's/^# \{0,1\}//'; exit 1
fi
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [[ -d ${1:-} ]]; then
    RUN=$(cd "$1" && pwd)
    shift
else
    [[ -f $CASE ]] || { echo "ERROR: case file CASE=$CASE not found" >&2; exit 1; }
    name=$("${PY:-python3}" -c 'import sys, tomllib
print(tomllib.load(open(sys.argv[1], "rb"))["case"]["name"])' "$CASE")
    RUN=${RUNS:-runs}/$name/sparta
    [[ -d $RUN ]] || { echo "ERROR: no run directory $RUN (from CASE=$CASE)" >&2; exit 1; }
    echo "run: $RUN (from CASE=$CASE)"
    RUN=$(cd "$RUN" && pwd)
fi
DUMPS=("$@")

ENV_FILE=${ENV_FILE:-hpc_env.sh}
if [[ -f $ENV_FILE ]]; then set +u; source "$ENV_FILE"; set -u; fi

PVPYTHON=${PVPYTHON:-pvpython}
SPARTA=${SPARTA:-spa_mpi}
command -v "$PVPYTHON" >/dev/null || { echo "ERROR: $PVPYTHON not found (set PVPYTHON)" >&2; exit 1; }
spa_bin=$(command -v "$SPARTA" || true)
spa_src=${spa_bin:+$(dirname "$(readlink -f "$spa_bin")")}
SPARTA_TOOLS=${SPARTA_TOOLS:-${spa_src:+$spa_src/../tools/paraview}}
[[ -n $SPARTA_TOOLS && -f $SPARTA_TOOLS/grid2paraview.py ]] || {
    echo "ERROR: no grid2paraview.py in '${SPARTA_TOOLS}' (set SPARTA_TOOLS to sparta/tools/paraview)" >&2; exit 1; }
SPARTA_TOOLS=$(cd "$SPARTA_TOOLS" && pwd)

cd "$RUN"
if [[ ${#DUMPS[@]} -eq 0 ]]; then
    mapfile -t DUMPS < <(ls flow.*.dump 2>/dev/null | sort -t. -k2,2n)
fi
[[ ${#DUMPS[@]} -gt 0 ]] || { echo "ERROR: no flow.<step>.dump in $RUN" >&2; exit 1; }
# before anything is replaced: a mistyped run directory also ends up here, as a dump name
for f in "${DUMPS[@]}"; do
    [[ -f $f ]] || { echo "ERROR: '$f' is neither a run directory nor a dump in $RUN" >&2; exit 1; }
done
[[ -f paraview_grid.txt ]] || { echo "ERROR: no paraview_grid.txt in $RUN: rerun sparta/setup.py" >&2; exit 1; }

# ---- the grid the dumps are on ------------------------------------------------------------
newest_restart=$(ls -t restart.*.sparta 2>/dev/null | head -1 || true)
if [[ ! -f grid_final.sparta ]]; then
    [[ -n $newest_restart ]] || { echo "ERROR: no grid_final.sparta and no restart file to recover it from" >&2; exit 1; }
    SPA_SERIAL=${SPA_SERIAL:-$([[ -n $spa_src && -x $spa_src/spa_serial ]] && echo "$spa_src/spa_serial" || echo spa_serial)}
    command -v "$SPA_SERIAL" >/dev/null || { echo "ERROR: $SPA_SERIAL not found (set SPA_SERIAL)" >&2; exit 1; }
    echo "recovering grid_final.sparta from $newest_restart"
    {
        echo "# Written by sparta/to_paraview.sh: the grid from a restart file, no steps taken"
        echo "seed            12345"
        echo "read_restart    $newest_restart"
        # boundary and wall models are not in the restart file, and SPARTA needs them to start
        grep -E '^(surf_collide|surf_react|surf_modify|bound_modify) ' in.continue || true
        echo "write_grid      grid_final.sparta"
    } > in.paraview_grid
    "$SPA_SERIAL" -in in.paraview_grid -log log.paraview_grid -screen none \
        || { echo "ERROR: grid recovery failed, see $RUN/log.paraview_grid" >&2; exit 1; }
elif [[ -n $newest_restart && $newest_restart -nt grid_final.sparta ]]; then
    echo "note: $newest_restart is newer than grid_final.sparta; the grid only changes in the hold," \
         "so this is fine unless the run was set up again"
fi

# ---- convert -------------------------------------------------------------------------------
# the converters take a bare output name (no directory), so they run inside paraview/
mkdir -p paraview
rm -rf paraview/flow paraview/flow.pvd paraview/flow_cells paraview/flow_cells.pvd \
       paraview/flow_mean paraview/flow_mean.pvd paraview/flow_cells_mean paraview/flow_cells_mean.pvd \
       paraview/nozzle paraview/nozzle.pvd
sed "s|^read_grid .*|read_grid       $RUN/grid_final.sparta|" paraview_grid.txt > paraview/grid.txt

# copies of the dumps with physical names, pressure and Mach number, and their mean
src=()
mean=
if [[ -f flow_columns.txt ]]; then
    tmp=$(mktemp -d "$RUN/paraview/.dumps.XXXXXX")
    trap 'rm -rf "$tmp"' EXIT
    "$PVPYTHON" "$HERE/paraview_dumps.py" "$RUN" "$tmp" ${MEAN_FROM:+--mean-from "$MEAN_FROM"} "${DUMPS[@]}"
    for f in "${DUMPS[@]}"; do src+=("$tmp/$(basename "$f")"); done
    [[ ! -f $tmp/flow_mean.dump ]] || mean=$tmp/flow_mean.dump
else
    echo "note: no flow_columns.txt (run set up before it existed): the arrays keep SPARTA's names" \
         "(f_avg[1] ...) and there is no pressure, Mach number or mean; rerun sparta/setup.py," \
         "when SPARTA isn't running here, to get them"
    for f in "${DUMPS[@]}"; do src+=("$(readlink -f "$f")"); done
fi

echo "converting ${#DUMPS[@]} flow dump(s) with $SPARTA_TOOLS/grid2paraview.py"
(cd paraview && "$PVPYTHON" "$SPARTA_TOOLS/grid2paraview.py" grid.txt flow_cells -r "${src[@]}")
[[ -z $mean ]] || (cd paraview && "$PVPYTHON" "$SPARTA_TOOLS/grid2paraview.py" grid.txt flow_cells_mean -r "$mean")
surf=()   # the outline to cut out of the display grids (setup.py writes one of the two, or none)
for f in body.surf nozzle.surf; do
    if [[ -f $f ]]; then surf=("$RUN/$f"); break; fi
done
echo "copying each cell's values to its own corners (point data) for display${surf:+, trimmed to the gas along $(basename "${surf[0]}")}"
(cd paraview && "$PVPYTHON" "$HERE/paraview_points.py" flow_cells.pvd flow "${surf[@]}")
[[ -z $mean ]] || (cd paraview && "$PVPYTHON" "$HERE/paraview_points.py" flow_cells_mean.pvd flow_mean "${surf[@]}")
if [[ -f nozzle.surf ]]; then
    (cd paraview && "$PVPYTHON" "$SPARTA_TOOLS/surf2paraview.py" "$RUN/nozzle.surf" nozzle > /dev/null)
fi
echo "wrote $RUN/paraview/: open flow.pvd$([[ -n $mean ]] && echo ", flow_mean.pvd" || true)" \
     "$([[ -f nozzle.surf ]] && echo "and nozzle.pvd" || true) (flow_cells*.pvd: cell data, for contours)"
