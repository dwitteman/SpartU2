#!/usr/bin/env bash
# Convert a SPARTA run's output to ParaView with SPARTA's own tools/paraview converters.
#
#   bash sparta/to_paraview.sh runs/<name>/sparta [DUMP ...]
#
# Writes into runs/<name>/sparta/paraview/ (replacing what is there):
#   flow.pvd + flow/     every flow.<step>.dump on the final (adapted) grid, one time step each
#   nozzle.pvd + nozzle/ the nozzle wall and faceplate outline (when the run has nozzle.surf)
# Open both in ParaView. Pass DUMP files (names in the run directory) to convert only those.
#
# Names: the arrays get physical names from flow_columns.txt, which sparta/setup.py writes next
# to the dumps: number_density [1/m3], mass_density [kg/m3], axial_velocity and radial_velocity
# [m/s], temperature [K], su2_number_density, su2_mean_free_path (per-species columns follow
# with a background gas). grid2paraview.py names each array after its dump column, so the
# ITEM: CELLS header is rewritten in temporary copies of the dumps; the dumps are not changed.
# Without flow_columns.txt (a run set up before it existed) SPARTA's names stay (f_avg[1] ...).
#
# The grid: grid2paraview.py needs the grid the dumps are on, in read_grid format. Runs set up
# by sparta/setup.py write it as grid_final.sparta at the end of in.sparta / in.continue. If it
# is missing (an older run, or one still going), it is recovered from the newest restart file
# with a zero-step serial SPARTA run (read_restart + write_grid).
#
# Environment (defaults in brackets):
#   PVPYTHON       ParaView's Python, which the converters need [pvpython]
#   SPARTA_TOOLS   SPARTA's tools/paraview directory [found from the SPARTA binary]
#   SPA_SERIAL     serial SPARTA, for the grid recovery [spa_serial next to $SPARTA, or on PATH]
#   SPARTA         as in run_case.sh [spa_mpi]
set -euo pipefail

[[ $# -ge 1 && -d $1 ]] || { sed -n '2,4p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
RUN=$(cd "$1" && pwd)
shift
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
[[ -f paraview_grid.txt ]] || { echo "ERROR: no paraview_grid.txt in $RUN: rerun sparta/setup.py" >&2; exit 1; }

# ---- the grid the dumps are on ------------------------------------------------------------
newest_restart=$(ls restart.*.sparta 2>/dev/null | sort -t. -k2,2n | tail -1 || true)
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
rm -rf paraview/flow paraview/flow.pvd paraview/nozzle paraview/nozzle.pvd
sed "s|^read_grid .*|read_grid       $RUN/grid_final.sparta|" paraview_grid.txt > paraview/grid.txt

# physical names: copies of the dumps with the ITEM: CELLS header renamed by flow_columns.txt
# (first field = SPARTA column, second = name; columns it doesn't list keep their names)
RENAME_AWK='
BEGIN {
    while ((getline line < map) > 0) {
        if (line ~ /^[ \t]*#/ || line ~ /^[ \t]*$/) continue
        split(line, f)
        name[f[1]] = f[2]
    }
    close(map)
}
!done && /^ITEM: CELLS/ {
    out = "ITEM: CELLS"
    for (i = 3; i <= NF; i++) out = out " " (($i in name) ? name[$i] : $i)
    print out
    done = 1
    next
}
{ print }'
src=()
if [[ -f flow_columns.txt ]]; then
    tmp=$(mktemp -d "$RUN/paraview/.dumps.XXXXXX")
    trap 'rm -rf "$tmp"' EXIT
    for f in "${DUMPS[@]}"; do
        awk -v map=flow_columns.txt "$RENAME_AWK" "$f" > "$tmp/$(basename "$f")"
        src+=("$tmp/$(basename "$f")")
    done
    echo "arrays: $(sed -n '/^ITEM: CELLS /{s/^ITEM: CELLS //p;q;}' "${src[0]}")"
else
    echo "note: no flow_columns.txt (run set up before it existed): the arrays keep SPARTA's" \
         "names (f_avg[1] ...); rerun sparta/setup.py, when SPARTA isn't running here, for physical names"
    for f in "${DUMPS[@]}"; do src+=("$(readlink -f "$f")"); done
fi

echo "converting ${#DUMPS[@]} flow dump(s) with $SPARTA_TOOLS/grid2paraview.py"
(cd paraview && "$PVPYTHON" "$SPARTA_TOOLS/grid2paraview.py" grid.txt flow -r "${src[@]}")
if [[ -f nozzle.surf ]]; then
    (cd paraview && "$PVPYTHON" "$SPARTA_TOOLS/surf2paraview.py" "$RUN/nozzle.surf" nozzle > /dev/null)
fi
echo "wrote $RUN/paraview/flow.pvd$([[ -f nozzle.surf ]] && echo " and nozzle.pvd" || true)"
