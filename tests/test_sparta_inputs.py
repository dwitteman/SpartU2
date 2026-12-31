"""SPARTA input generation in sparta/setup.py: hold, grid adaptation, continuation.
String checks only; never runs SPARTA."""
import re

import pytest

from sparta.setup import (adapt_hold, flow_columns, flow_columns_text, hold_images, in_continue, in_run,
                          output_settings, output_steps)

BOX = (0.005, 0.12, 0.0, 0.06)
IO = dict(out_every=5000, avg_steps=2500, restart_every=10000)
# end of every run: the restart, then a one-off dump of the final (adapted) grid
FINAL = ["write_restart restart.*.sparta", "write_grid grid_final.sparta", "undump flow",
         "dump gridfinal grid all 1 grid_final.*.dump id xlo ylo xhi yhi vol", "run 0", "undump gridfinal"]


def commands(text):
    """Non-comment, non-blank lines, whitespace-normalised."""
    return [" ".join(l.split()) for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]


def index_of(cmds, pattern):
    return next(i for i, c in enumerate(cmds) if re.match(pattern, c))


def test_adapt_hold_defaults_and_checks():
    h = adapt_hold({"sparta": {"hold_steps": 25000, "ppc_target": 20}})
    assert h == dict(steps=25000, adapt=True, window=1000, refine=80.0, coarsen=20.0, adapt_steps=0, cycles=4)
    assert adapt_hold({"sparta": {}})["steps"] == 0
    with pytest.raises(SystemExit, match="divide hold_steps"):
        adapt_hold({"sparta": {"hold_steps": 25000, "adapt_window": 3000}})
    with pytest.raises(SystemExit, match="below adapt_refine_count"):
        adapt_hold({"sparta": {"hold_steps": 25000, "adapt_refine_count": 10, "adapt_coarsen_count": 10}})


def test_run_with_hold_orders_hold_adapt_then_averaging():
    hold = adapt_hold({"sparta": {"hold_steps": 25000, "ppc_target": 20}})
    c = commands(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, **IO))
    order = [r"run 24000$", r"fix hold_n ave/grid all 1 1000 1000 c_hold_n\[1\]$", r"run 1000$",
             r"adapt_grid all refine coarsen value f_hold_n 80 20 combine sum$", r"unfix hold_n$",
             r"balance_grid rcb part$", r"write_restart", r"run 1$", r"fix avg ave/grid",
             r"dump flow grid all 5000", r"run 9999$"]
    idx = [index_of(c, p) for p in order]
    assert idx == sorted(idx)
    assert c[-len(FINAL):] == FINAL  # restart after the hold and at the end, then the final grid
    # total = hold + run_steps
    assert sum(int(m.group(1)) for x in c if (m := re.fullmatch(r"run (\d+)", x))) == 25000 + 10000


def test_run_without_hold_has_no_adaptation():
    c = commands(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, **IO))
    assert not any("adapt_grid" in x or "hold_n" in x for x in c)
    assert [x for x in c if x.startswith("run ")] == ["run 1", "run 9999", "run 0"]


def test_hold_without_adapt_just_runs():
    hold = adapt_hold({"sparta": {"hold_steps": 20000, "adapt": False}})
    c = commands(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, **IO))
    assert not any("adapt_grid" in x for x in c)
    assert [x for x in c if x.startswith("run ")] == ["run 20000", "run 1", "run 9999", "run 0"]


def test_continue_reads_restart_and_does_not_adapt():
    c = commands(in_continue("case.toml", "n2", 10000, **IO))
    assert c.index("read_restart ${restart} balance rcb cell") < index_of(c, r"fix avg")
    assert not any("adapt_grid" in x for x in c)
    assert c[-len(FINAL) - 1:] == ["run ${target} upto"] + FINAL


def test_flow_columns_match_the_dump_and_name_each_column():
    for text in (in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, **IO),
                 in_continue("case.toml", "n2", 10000, **IO)):
        dump = next(x for x in commands(text) if x.startswith("dump flow grid"))
        assert dump.split()[6:] == [c for c, *_ in flow_columns(None, "N2")]
    assert [n for _, n, *_ in flow_columns(None, "N2")] == [
        "id", "xc", "yc", "number_density", "mass_density", "axial_velocity", "radial_velocity",
        "temperature", "azimuthal_velocity", "su2_number_density", "su2_mean_free_path"]
    # w comes after the temperature, so f_avg[1-5] mean what they did before it was added
    text = in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, **IO)
    assert "compute g grid all gas nrho massrho u v w" in commands(text)
    assert any(x.endswith("c_g[1] c_g[2] c_g[3] c_g[4] c_th[1] c_g[5]") for x in commands(text))
    # flow_columns.txt as sparta/to_paraview.sh reads it: first field -> second field
    rows = [l.split() for l in flow_columns_text("case.toml", None, "N2").splitlines()
            if l.strip() and not l.startswith("#")]
    names = {r[0]: r[1] for r in rows}
    assert names["id"] == "id"  # grid2paraview.py needs the id column under that name
    assert (names["f_avg[1]"], names["f_avg[5]"], names["f_avg[6]"], names["g_lambda"]) == \
        ("number_density", "temperature", "azimuthal_velocity", "su2_mean_free_path")


def test_hold_images_settings():
    assert hold_images({"sparta": {}}, BOX, 25000, 5e22) is None
    img = hold_images({"sparta": {"image_every": 500}}, BOX, 25000, 5e22)
    Lx, Ly = BOX[1] - BOX[0], BOX[3] - BOX[2]
    assert img["width"] == 1600 and img["height"] % 2 == 0
    assert abs(img["height"] / img["width"] - Ly / Lx) < 2 / img["width"]
    # picture height in metres = 2 max(Lx, Ly, 1 m) / zoom: just over the domain radius
    assert Ly < 2 * 1.0 / img["zoom"] < 1.02 * Ly
    assert (img["lo"], img["hi"], img["avg"]) == (18, 23, 100)
    with pytest.raises(SystemExit, match="transient hold"):
        hold_images({"sparta": {"image_every": 500}}, BOX, 0, 5e22)
    with pytest.raises(SystemExit, match="image_avg_steps"):
        hold_images({"sparta": {"image_every": 500, "image_avg_steps": 600}}, BOX, 25000, 5e22)


def test_particle_images_are_the_default_with_walls_drawn():
    hold = adapt_hold({"sparta": {"hold_steps": 25000}})
    hold["images"] = hold_images({"sparta": {"image_every": 500}}, BOX, 25000, 5e22)
    assert hold["images"]["style"] == "particles"
    walls = dict(T=300.0)
    text = in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, walls=walls, **IO)
    c = commands(text)
    joined = text.replace("&\n", " ")  # SPARTA joins lines continued with &
    dump = next(l for l in joined.splitlines() if l.startswith("dump            img image"))
    assert "type type pdiam" in dump and "surf one" in dump and "grid" not in dump
    assert "dump_modify img pad 7 backcolor black" in c
    order = [r"dump img image", r"run 24000$", r"run 1000$", r"undump img$", r"adapt_grid"]
    idx = [index_of(c, q) for q in order]
    assert idx == sorted(idx)
    assert not any(x.startswith(("unfix img", "uncompute img")) for x in c)
    # no walls: no surf drawing
    text = in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, **IO)
    assert "image" in text and "surf one" not in text


def test_images_only_during_the_hold():
    hold = adapt_hold({"sparta": {"hold_steps": 25000}})
    hold["images"] = hold_images({"sparta": {"image_every": 500, "image_style": "density"}}, BOX, 25000, 5e22)
    text = in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, **IO)
    c = commands(text)
    order = [r"fix img ave/grid all 1 100 500 v_img_lgn$", r"dump img image all 500 image\.\*\.ppm",
             r"run 24000$", r"run 1000$", r"undump img$", r"unfix img$", r"uncompute img$",
             r"adapt_grid", r"fix avg ave/grid"]
    idx = [index_of(c, q) for q in order]
    assert idx == sorted(idx)
    assert "&\n" in text  # long dump line continued with &, which SPARTA joins
    no_adapt = adapt_hold({"sparta": {"hold_steps": 20000, "adapt": False}})
    no_adapt["images"] = hold["images"]
    c = commands(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=no_adapt, **IO))
    assert index_of(c, r"run 20000$") < index_of(c, r"undump img$") < index_of(c, r"run 1$")


def test_adaptation_cycles_after_the_hold():
    hold = adapt_hold({"sparta": {"hold_steps": 25000, "adapt_steps": 20000, "adapt_cycles": 4}})
    c = commands(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, **IO))
    adapts = [i for i, x in enumerate(c) if x.startswith("adapt_grid")]
    assert len(adapts) == 4
    # the hold runs on its own, then each cycle: 4000 steps, 1000 averaged, adapt, rebalance
    assert c[index_of(c, r"run ") ] == "run 25000"
    cycle = ["run 4000", "compute hold_n grid all gas n", "fix hold_n ave/grid all 1 1000 1000 c_hold_n[1]",
             "run 1000", "adapt_grid all refine coarsen value f_hold_n 80 20 combine sum", "unfix hold_n",
             "uncompute hold_n", "balance_grid rcb part"]
    for a in adapts:
        assert c[a - 4:a + 4] == cycle
    # one restart after the last adaptation, before the averaged run; total = hold + adapt + run
    assert c[adapts[-1] + 4] == "write_restart restart.*.sparta"
    runs = [int(x.split()[1]) for x in c if re.match(r"run \d+$", x)]
    assert sum(runs) == 25000 + 20000 + 10000


def test_adaptation_cycle_checks():
    with pytest.raises(SystemExit, match="divide adapt_steps"):
        adapt_hold({"sparta": {"hold_steps": 25000, "adapt_steps": 20000, "adapt_cycles": 3}})
    with pytest.raises(SystemExit, match="adapt_window"):
        adapt_hold({"sparta": {"hold_steps": 25000, "adapt_steps": 2000, "adapt_cycles": 4}})  # cycle 500 < window
    with pytest.raises(SystemExit, match="adapt = true"):
        adapt_hold({"sparta": {"hold_steps": 25000, "adapt_steps": 20000, "adapt": False}})


def test_averages_sample_every_n_steps():
    fix = lambda text: next(x for x in commands(text) if x.startswith("fix avg ave/grid")).split()[4:7]
    assert fix(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, **IO)) == ["1", "2500", "5000"]
    # every 10th step of the last 2500: 250 samples, dumped every 5000 steps
    assert fix(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, sample_every=10, **IO)) == ["10", "250", "5000"]
    assert fix(in_continue("case.toml", "n2", 10000, sample_every=10, **IO)) == ["10", "250", "5000"]


def test_output_settings_checks():
    sp = lambda **k: {"sparta": k}
    assert output_settings(sp(output_every=20000, average_steps=20000, sample_every=10), 1020000, 500000) == \
        dict(out_every=20000, avg_steps=20000, sample_every=10, restart_every=500000, restart_keep_all=False)
    # the output interval need not divide the hold or the run any more
    assert output_settings(sp(output_every=100000, average_steps=100000), 1020000, 500000)["out_every"] == 100000
    assert output_settings(sp(), 25000, 10000)["out_every"] == 5000  # default: gcd of the two
    with pytest.raises(SystemExit, match="sample_every = 3 must divide"):
        output_settings(sp(output_every=20000, average_steps=20000, sample_every=3), 0, 100000)
    with pytest.raises(SystemExit, match="ends before the first averaged output"):
        output_settings(sp(output_every=100000), 1020000, 150000)


def test_averaging_starts_on_the_first_multiple_of_output_every_after_the_hold():
    assert output_steps(1020000, 500000, 100000) == dict(start=1100000, end=1520000, dumps=4, last=1500000,
                                                         tail=20000)
    assert output_steps(25000, 10000, 5000) == dict(start=25000, end=35000, dumps=2, last=35000, tail=0)
    hold = adapt_hold({"sparta": {"hold_steps": 24000, "adapt": False}})
    c = commands(in_run("case.toml", BOX, "N2", "n2", 1e17, 1e-8, 10000, hold=hold, **IO))
    # 24000 -> 25000 without averaging, one step, then to 34000 (one dump, at 30000)
    assert [x for x in c if x.startswith("run ")] == ["run 24000", "run 1000", "run 1", "run 8999", "run 0"]
    assert index_of(c, r"run 1000$") < index_of(c, r"run 1$") < index_of(c, r"fix avg")


def test_continuation_starts_averaging_on_a_multiple_of_output_every():
    c = commands(in_continue("case.toml", "n2", 10000, **IO))
    i = c.index("variable align equal ceil(step/5000)*5000")
    assert c[i + 1:i + 3] == ["run ${align} upto", "run 1"]
    assert c.index("read_restart ${restart} balance rcb cell") < i < index_of(c, r"fix avg")


def test_restart_files_overwrite_in_turn_unless_all_are_kept():
    case = {"sparta": {"output_every": 5000, "restart_every": 10000}}
    for keep, files in ((False, "restart.a.sparta restart.b.sparta"), (True, "restart.*.sparta")):
        case["sparta"]["restart_keep_all"] = keep
        io = output_settings(case, 0, 20000)
        for text in (in_run("c", BOX, "N2", "n2", 1e17, 1e-8, 20000, **io), in_continue("c", "n2", 20000, **io)):
            assert f"restart 10000 {files}" in commands(text)
