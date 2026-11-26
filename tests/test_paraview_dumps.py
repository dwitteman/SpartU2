"""sparta/paraview_dumps.py: pressure, Mach number and the pooled mean of flow dumps (no SPARTA run)."""
import numpy as np
import pytest

from sparta.paraview_dumps import KB, derived, mean, pooled_temperature, read_gas

M_N2, M_AR = 4.6518e-26, 6.63e-26
N2 = {"N2": (M_N2, 2)}


def window(rng, count, drift):
    """Particle velocities in one averaging window, and the SPARTA values for it: mass-averaged
    velocity and thermal/grid temperature [sum m|c|^2 - |sum m c|^2 / sum m] / (3 k N)."""
    c = rng.normal(0.0, 300.0, (count, 3)) + drift
    U = c.mean(0)
    return c, U, M_N2 * ((c - U) ** 2).sum(1).mean() / (3 * KB)


def test_pooled_temperature_is_one_long_window():
    rng = np.random.default_rng(3)
    counts = [3, 1, 5, 2, 8, 1]  # a sparse cell: some windows see a single particle (T = 0)
    W = [window(rng, k, np.array([700.0, 20.0, 0.0])) for k in counts]
    n = np.array([[float(k)] for k in counts])  # rows are dumps, one cell; n is per window
    U = np.array([w[1] for w in W])
    T = np.array([[w[2]] for w in W])
    c = np.vstack([w[0] for w in W])
    T_all = M_N2 * ((c - c.mean(0)) ** 2).sum(1).mean() / (3 * KB)
    vel = {"axial_velocity": U[:, :1], "radial_velocity": U[:, 1:2], "azimuthal_velocity": U[:, 2:3]}
    assert pooled_temperature(T, n, M_N2 * n, vel)[0] == pytest.approx(T_all, rel=1e-12)
    # per species: weights are number densities and the species mass multiplies the spread
    assert pooled_temperature(T, n, n, vel, M_N2)[0] == pytest.approx(T_all, rel=1e-12)
    # averaging the dump temperatures reads low
    assert (n * T).sum() / n.sum() < 0.95 * T_all
    # without the azimuthal mean, its spread is taken as the radial one
    no_w = {k: v for k, v in vel.items() if k != "azimuthal_velocity"}
    as_r = dict(no_w, azimuthal_velocity=vel["radial_velocity"])
    assert pooled_temperature(T, n, M_N2 * n, no_w)[0] == \
        pytest.approx(pooled_temperature(T, n, M_N2 * n, as_r)[0], rel=1e-12)


def test_pressure_and_mach_for_one_gas():
    C = {"number_density": np.array([1e21, 3e19, 0.0]), "mass_density": np.array([1e21, 3e19, 0]) * M_N2,
         "axial_velocity": np.array([600.0, 10.0, 0.0]), "radial_velocity": np.array([80.0, 0.0, 0.0]),
         "temperature": np.array([150.0, 0.0, 0.0])}
    out = dict(derived(C, N2))
    assert out["pressure"] == pytest.approx(C["number_density"] * KB * C["temperature"])
    a = np.sqrt(1.4 * KB * 150.0 / M_N2)
    assert out["mach_number"][0] == pytest.approx(np.hypot(600, 80) / a)
    assert list(out["mach_number"][1:]) == [0.0, 0.0]  # no temperature, or no gas: 0
    assert [x for x, _ in derived(C, {})] == ["pressure"]  # gas unknown: no Mach number


def test_mixture_gamma_and_mean_molecular_mass():
    n2, ar = np.array([3e20]), np.array([1e20])
    C = {"number_density": n2 + ar, "mass_density": n2 * M_N2 + ar * M_AR,
         "number_density_N2": n2, "number_density_Ar": ar, "temperature": np.array([200.0]),
         "axial_velocity": np.array([500.0]), "radial_velocity": np.array([0.0])}
    M = dict(derived(C, {"N2": (M_N2, 2), "Ar": (M_AR, 0)}))["mach_number"][0]
    gamma = (0.75 * 7 + 0.25 * 5) / (0.75 * 5 + 0.25 * 3)
    m = (0.75 * M_N2 + 0.25 * M_AR)
    assert M == pytest.approx(500 / np.sqrt(gamma * KB * 200 / m))


def test_mean_weights_velocity_by_mass_and_keeps_ids():
    a = {"id": np.array([7.0, 9.0]), "number_density": np.array([2.0, 0.0]), "mass_density": np.array([2.0, 0.0]),
         "axial_velocity": np.array([100.0, 0.0]), "temperature": np.array([10.0, 0.0])}
    b = {"id": np.array([7.0, 9.0]), "number_density": np.array([6.0, 0.0]), "mass_density": np.array([6.0, 0.0]),
         "axial_velocity": np.array([200.0, 0.0]), "temperature": np.array([10.0, 0.0])}
    M = mean([a, b], list(a), {})
    assert list(M["id"]) == [7, 9] and list(M["number_density"]) == [4.0, 0.0]
    assert M["axial_velocity"][0] == pytest.approx((2 * 100 + 6 * 200) / 8)  # mass-weighted, not 150
    assert M["axial_velocity"][1] == 0.0 and M["temperature"][1] == 0.0  # never any particles


def test_gas_from_the_run_inputs(tmp_path):
    (tmp_path / "in.sparta").write_text("dimension 2\nspecies         n2.species N2\nmixture gas N2\n")
    (tmp_path / "n2.species").write_text("# ID molwt mass rotdof ...\nN2  28.0134   4.6518E-26  2  0.2  2  1.9e-5  3371.0  1.0  0.0\n")
    assert read_gas(tmp_path) == {"N2": (4.6518e-26, 2)}
    assert read_gas(tmp_path / "missing") == {}
