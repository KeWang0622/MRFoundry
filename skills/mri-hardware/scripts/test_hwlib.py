"""Analytic checks for mrfoundry_hwlib (python test_hwlib.py). Every test prints PASS, FAIL or SKIPPED.

Truth is a closed form or a forward model written here. A test name that ends with "(convention)" pins a
stated convention."""

import ast
import contextlib
import io
import json
import os
import re
import subprocess
import sys
import warnings

import numpy as np
from scipy.optimize import lsq_linear

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mrfoundry_hwlib as hw  # noqa: E402

_failed = []


def check(name, fn):
    """Run one test and print PASS, FAIL with the reason, or SKIPPED with the reason that the test returns."""
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            skipped = fn()
    except Exception as e:
        _failed.append(name)
        print("FAIL %s: %s: %s" % (name, type(e).__name__, str(e)[:160]))
    else:
        print("SKIPPED %s: %s" % (name, skipped) if skipped else "PASS " + name)


def said(fn, *a, **k):
    """(result, printed text, warning texts) of one call."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = fn(*a, **k)
    return out, buf.getvalue(), [str(x.message) for x in w]


def raises(fn, *a, **k):
    """Message of the ValueError that the call raises."""
    try:
        fn(*a, **k)
    except ValueError as e:
        return str(e)
    raise AssertionError("no ValueError: a result was returned")


def wrapped_phase(f, te, phi0=1.1, noise=0.0, seed=0):
    """Wrapped phase [..., echo] of a signal with frequency f (Hz) and phase phi0 at TE = 0, plus Gaussian noise."""
    ph = np.angle(np.exp(1j * (phi0 + 2 * np.pi * np.asarray(f)[..., None] * np.asarray(te))))
    return ph + noise * np.random.default_rng(seed).normal(size=ph.shape)


# ---- points on the axis of the coils ----
R = 0.1
z = np.linspace(-0.2, 0.2, 21)
pts = np.stack([np.zeros_like(z), np.zeros_like(z), z], -1)

# ---- grid, ball and second-order shim channels; every draw from rng is made in this part, in this order ----
g = np.linspace(-0.1, 0.1, 21)
X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
rng = np.random.default_rng(1)
coef_true = {k: rng.normal() for k in hw.solid_harmonics(0, 0, 0, 2)}
ball = X**2 + Y**2 + Z**2 <= 0.08**2
basis = hw.solid_harmonics(X, Y, Z, order=2, r0=0.1)
maps = [basis[k] * 50.0 for k in ["X", "Y", "Z", "Z2", "ZX", "ZY", "X2-Y2", "XY"]]  # Hz per A at r0
c_true = rng.uniform(-1, 1, len(maps))
dist = -sum(c * m for c, m in zip(c_true, maps)) + 30.0

# ---- correlated noise of four coils, its covariance and the Roemer combination of the noise alone ----
C, Ns = 4, 200000
Lc = rng.normal(size=(C, C)) + 1j * rng.normal(size=(C, C))
psi_true = Lc @ Lc.conj().T / C + np.eye(C)
noise = np.linalg.cholesky(psi_true) @ (
    (rng.normal(size=(C, Ns)) + 1j * rng.normal(size=(C, Ns))) / np.sqrt(2)
)
psi = hw.noise_covariance(noise)
sens = rng.normal(size=(C, 50)) + 1j * rng.normal(size=(C, 50))
comb = hw.roemer_combine(noise.reshape(C, 4000, 50), np.repeat(sens[:, None, :], 4000, 1), psi)

# ---- wrapped multi-echo phase with a phase at TE = 0 per voxel and uneven echo times ----
te_m = np.array([0.0021, 0.0034, 0.0057, 0.0081])
f_true = rng.uniform(-300, 300, size=500)
phi0_m = rng.uniform(-np.pi, np.pi, size=500)
ph_m = wrapped_phase(f_true, te_m, phi0_m[:, None]) + 0.01 * rng.normal(size=(500, 4))

# ---- oblique, off-centre voxel-to-world affine (mm) ----
aff = np.array(
    [[1.8, 0.3, 0.0, -50.0], [-0.2, 1.9, 0.4, 20.0], [0.1, -0.3, 2.5, -10.0], [0, 0, 0, 1]]
)


def t_loop_on_axis():
    b = hw.biot_savart(pts, hw.circle_path(R, 720), current=2.0)
    ref = hw.loop_bz_on_axis(R, z, current=2.0)
    assert (
        np.max(np.abs(b[:, 2] - ref) / ref) < 1e-4
        and np.max(np.abs(b[:, :2])) < 1e-12 * ref.max() + 1e-15
    )
    print("     max rel err %.1e" % np.max(np.abs(b[:, 2] - ref) / ref))


check("loop on-axis Bz matches analytic", t_loop_on_axis)


def t_long_wire():
    d = 0.01
    wire = np.array([[0, 0, -100.0], [0, 0, 100.0]])
    bw = hw.biot_savart([[d, 0, 0]], wire, current=3.0, closed=False)[0]
    assert abs(bw[1] - hw.MU0 * 3.0 / (2 * np.pi * d)) / bw[1] < 1e-6 and abs(bw[0]) < 1e-15


check("long straight wire: B = mu0 I / (2 pi d), direction +y for +z current", t_long_wire)


def t_helmholtz():
    N = 25
    bh = (
        hw.biot_savart(pts, hw.circle_path(R, 720, z=-R / 2), N)
        + hw.biot_savart(pts, hw.circle_path(R, 720, z=R / 2), N)
    )[:, 2]
    b_center = (4 / 5) ** 1.5 * hw.MU0 * N / R
    assert abs(bh[10] - b_center) / b_center < 1e-4
    inner = np.abs(z) <= 0.02 * 1.0001
    assert np.max(np.abs(bh[inner] - bh[10]) / bh[10]) < 2e-3


check(
    "Helmholtz pair: centre field (4/5)^1.5 mu0 N I / R; uniform within 0.2% over +/-0.2R",
    t_helmholtz,
)


def t_maxwell():
    sep = np.sqrt(3) * R
    xs = np.linspace(-0.01, 0.01, 11)
    gp = np.stack([np.zeros_like(xs), np.zeros_like(xs), xs], -1)
    bm = (
        hw.biot_savart(gp, hw.circle_path(R, 720, z=sep / 2), 1.0)
        - hw.biot_savart(gp, hw.circle_path(R, 720, z=-sep / 2), 1.0)
    )[:, 2]
    h = sep / 2
    g_an = 3 * hw.MU0 * R**2 * h / (R**2 + h**2) ** 2.5
    met = hw.gradient_metrics(gp, bm, axis=2)
    assert abs(met["efficiency_T_per_m_per_A"] - g_an) / g_an < 2e-3, (met, g_an)
    lin = hw.gradient_metrics(gp, 0.01 * xs + 1e-3, axis=2)
    assert abs(lin["G_T_per_m"] - 0.01) < 1e-12 and lin["max_abs_dev_T"] < 1e-15
    print(
        "     efficiency %.4f mT/m/A; max dev/(G r) %.1e"
        % (met["efficiency_mT_per_m_per_A"], met["max_dev_over_G_rmax"])
    )


check(
    "Maxwell pair gradient efficiency matches analytic; gradient_metrics is exact for a linear field",
    t_maxwell,
)


def t_solenoid():
    L, n_loops = 0.5, 400
    zs = np.linspace(-L / 2, L / 2, n_loops)
    paths = [hw.circle_path(0.05, 240, z=zz) for zz in zs]
    bs = sum(hw.biot_savart([[0, 0, 0]], p, 1.0)[0, 2] for p in paths)
    ref = hw.finite_solenoid_bz_center(n_loops / L, 1.0, L, 0.05)
    assert abs(bs - ref) / ref < 5e-3, (bs, ref)
    print("     rel err %.1e" % (abs(bs - ref) / ref))


check("finite solenoid centre field matches mu0 n I L/2 / sqrt((L/2)^2 + R^2)", t_solenoid)


def t_harmonics():
    H = hw.solid_harmonics(X, Y, Z, order=3)
    hstep = g[1] - g[0]
    for k, v in H.items():
        lap = (
            sum(
                np.diff(v, 2, axis=a)[
                    tuple(slice(1, -1) if b != a else slice(None) for b in range(3))
                ]
                for a in range(3)
            )
            / hstep**2
        )
        assert np.max(np.abs(lap)) < 1e-8, k
    field = sum(c * hw.solid_harmonics(X, Y, Z, 2, r0=0.1)[k] for k, c in coef_true.items())
    fit = hw.fit_harmonics(field, X, Y, Z, order=2, r0=0.1)
    assert all(abs(fit["coefficients"][k] - coef_true[k]) < 1e-9 for k in coef_true)


check("solid harmonics are harmonic (order <= 3) and fits recover coefficients", t_harmonics)


def t_shim_bounds():
    sol = hw.shim_currents(dist, ball, maps, lower=-2, upper=2)
    assert (
        np.allclose(sol["currents"], c_true, atol=1e-8)
        and sol["std_after"] < 1e-8
        and abs(sol["offset"] + 30.0) < 1e-8
    )
    tight = hw.shim_currents(dist, ball, maps, lower=-0.3, upper=0.3)
    assert np.all(np.abs(tight["currents"]) <= 0.3 + 1e-9) and tight["std_after"] > 0
    tot = hw.shim_currents(dist, ball, maps, lower=-2, upper=2, total_abs_limit=1.5)
    assert (
        tot["sum_abs_current"] <= 1.5 + 1e-6
        and tot["std_after"] >= sol["std_after"]
        and tot["std_after"] < tot["std_before"]
    )


check(
    "shim currents: exact recovery within bounds; per-channel and total limits respected",
    t_shim_bounds,
)


def t_b1_rms_train():
    dt, A = 1e-5, 5e-6
    train = np.zeros(10000)
    for k0 in range(0, 10000, 1000):
        train[k0 : k0 + 100] = A
    assert abs(hw.b1_rms(train, dt) - A * np.sqrt(0.1)) < 1e-12
    assert abs(hw.b1_rms_of_train([A**2 * 100 * dt], 1000 * dt) - A * np.sqrt(0.1)) < 1e-12
    assert hw.b1_rms(train, dt, window_s=0.005) >= hw.b1_rms(train, dt)
    assert (
        abs(np.deg2rad(90) - 2 * np.pi * hw.GAMMA_BAR_1H * hw.b1_for_flip(90, 1e-3) * 1e-3) < 1e-12
    )


check("B1rms of a rectangular train = A sqrt(duty); flip-angle B1 consistent", t_b1_rms_train)


def t_sar():
    lim = hw.iec_sar_limits("normal", 0.0)
    assert (
        lim["whole_body"] == 2.0
        and lim["partial_body"] == 10.0
        and hw.iec_sar_limits("normal", 1.0)["partial_body"] == 2.0
    )
    assert lim["head"] == 3.2
    assert abs(hw.time_averaged_sar(np.r_[np.full(360, 4.0), np.zeros(360)], 1.0) - 4.0) < 1e-12
    assert abs(hw.sar_scale(1.0, 2.0, 2.0) - 16.0) < 1e-12


check("IEC SAR limits and time averaging", t_sar)


def t_pns_ramp():
    gr = np.r_[np.linspace(0, 0.04, 201), np.full(300, 0.04), np.linspace(0.04, 0, 201)]
    ts, pk = hw.effective_stimulus_duration(gr, 1e-6)
    assert np.allclose(ts, 200e-6) and np.allclose(pk, 200.0)
    assert (
        abs(hw.pns_threshold_dbdt(0.36e-3) - 40.0) < 1e-12
        and abs(hw.iec_dbdt_limit(0.36e-3) - 32.0) < 1e-12
    )
    assert abs(hw.dbdt_at_radius(200.0, 0.2) - 40.0) < 1e-12


check(
    "PNS: ts_eff of a linear ramp equals the ramp time; hyperbolic threshold and IEC fractions",
    t_pns_ramp,
)


def t_noise_roemer():
    W = hw.prewhitening_matrix(psi)
    assert np.allclose(hw.noise_covariance(W @ noise), np.eye(C), atol=1e-10)
    assert abs(np.var(comb) - 1.0) < 0.02
    print("     noise variance %.3f" % np.var(comb))


check("noise covariance, prewhitening and Roemer combination in SNR units", t_noise_roemer)


def t_snr_scale():
    assert abs(hw.snr_scale(10.0, b0_ratio=2.0, time_ratio=4.0) - 40.0) < 1e-12


check(
    "snr_scale: twice the field and four times the readout time give four times the SNR",
    t_snr_scale,
)


# ---- absolute currents with acquisition currents, KKT optimality check, world coordinates, field map ----
def t_shim_acquisition_currents():
    i_acq = np.array([0.4, -0.2, 0.1, 0.0, 0.3, -0.1, 0.2, 0.05])
    lim = 0.8
    # field map acquired with i_acq switched on
    measured = dist + np.tensordot(i_acq, np.array(maps), axes=(0, 0))
    sa = hw.shim_currents(
        measured, ball, maps, lower=-lim, upper=lim, current_during_acquisition=i_acq
    )
    sb = hw.shim_currents(dist, ball, maps, lower=-lim, upper=lim)
    assert (
        np.allclose(sa["absolute_currents"], sb["currents"], atol=1e-8)
        and abs(sa["frequency_adjust"] + sb["offset"]) < 1e-8
    )
    assert sa["kkt"]["ok"] and abs(sa["std_before"] - np.std(measured[ball])) < 1e-9


check(
    "shim with acquisition currents: absolute currents and centre-frequency change match the zero-current problem; KKT ok",
    t_shim_acquisition_currents,
)


def t_kkt_unscaled_solution():
    # a classic hand-written bug: scale columns for conditioning and forget to unscale the solution
    lim = 0.8
    Ab = np.stack([m_[ball] for m_ in maps], 1)
    bb = -dist[ball]
    sc = np.linalg.norm(Ab, axis=0)
    x_bug = lsq_linear(Ab * sc, bb, bounds=(-lim, lim)).x  # bounds and solution in scaled units
    assert not hw.bounded_lsq_kkt(Ab, bb, x_bug, -lim, lim)["ok"]
    x_fix = lsq_linear(Ab, bb, bounds=(-lim, lim), method="bvls").x
    assert hw.bounded_lsq_kkt(Ab, bb, x_fix, -lim, lim)["ok"]


check(
    "bounded_lsq_kkt flags an unscaled column-scaled solution and accepts the true constrained optimum",
    t_kkt_unscaled_solution,
)


def t_world_coords():
    wx, wy, wz = hw.voxel_world_coords(aff, (4, 5, 6))
    assert np.allclose([wx[1, 2, 3], wy[1, 2, 3], wz[1, 2, 3]], (aff @ [1, 2, 3, 1])[:3] * 1e-3)


check(
    "voxel_world_coords applies the full affine (oblique, off-centre) and converts mm to m",
    t_world_coords,
)


def t_fieldmap_phi0_uneven_te():
    fm = hw.fieldmap_multiecho(ph_m, te_m)
    assert np.max(np.abs(fm - f_true)) < 3.0
    print(f"     max error {np.max(np.abs(fm - f_true)):.2f} Hz")


check(
    "fieldmap_multiecho: wrapped phase with nonzero phi0 and uneven TEs",
    t_fieldmap_phi0_uneven_te,
)


# ---- field map: range, aliases, zero magnitude, input errors ----
TE_UNEVEN = np.array([0.0014, 0.0029, 0.0054, 0.0084])  # closest pair 1.5 ms: seed range +-333 Hz


def t_fieldmap_bound_equal_to_range():
    f = np.random.default_rng(21).uniform(-100, 100, 20000)
    err = (
        hw.fieldmap_multiecho(
            wrapped_phase(f, TE_UNEVEN, noise=0.02, seed=22), TE_UNEVEN, max_abs_hz=100.0
        )
        - f
    )
    assert np.max(np.abs(err)) < 10.0, (
        f"{int(np.sum(np.abs(err) > 10))} of {f.size} voxels wrong by > 10 Hz (max {np.max(np.abs(err)):.0f} Hz)"
    )


check(
    "fieldmap_multiecho: max_abs_hz equal to the true range does not fold a voxel",
    t_fieldmap_bound_equal_to_range,
)


def t_fieldmap_closest_pair_not_first():
    # first pair 3.0 ms: +-167 Hz; closest pair 0.8 ms: +-625 Hz
    te = np.array([0.0015, 0.0045, 0.0053])
    f = np.linspace(-400, 400, 801)
    err = hw.fieldmap_multiecho(wrapped_phase(f, te), te) - f
    assert np.max(np.abs(err)) < 1e-6, (
        f"{int(np.sum(np.abs(err) > 1))} of {f.size} voxels wrong by > 1 Hz (max {np.max(np.abs(err)):.0f} Hz)"
    )


check(
    "fieldmap_multiecho: the closest echo pair sets the range (TE 1.5, 4.5, 5.3 ms)",
    t_fieldmap_closest_pair_not_first,
)


def t_fieldmap_bound_widens_range_for_uneven_te():
    f = np.linspace(-590, 590, 1181)
    err = hw.fieldmap_multiecho(wrapped_phase(f, TE_UNEVEN), TE_UNEVEN, max_abs_hz=600.0) - f
    assert np.max(np.abs(err)) < 1e-6, (
        f"{int(np.sum(np.abs(err) > 1))} of {f.size} voxels wrong by > 1 Hz (max {np.max(np.abs(err)):.0f} Hz)"
    )
    f = np.random.default_rng(23).uniform(-550, 550, 5000)
    mag = np.random.default_rng(24).uniform(0.5, 2.0, (5000, 4))
    err = (
        hw.fieldmap_multiecho(
            wrapped_phase(f, TE_UNEVEN, noise=0.02, seed=25), TE_UNEVEN, mag, 600.0
        )
        - f
    )
    assert np.max(np.abs(err)) < 10.0, (
        f"noisy: {int(np.sum(np.abs(err) > 10))} of {f.size} voxels wrong by > 10 Hz"
    )


check(
    "fieldmap_multiecho: max_abs_hz widens the range for uneven echo times",
    t_fieldmap_bound_widens_range_for_uneven_te,
)


def t_fieldmap_bound_keeps_seed_when_aliases_are_not_separable():
    # nearly uniform: the aliases 327 Hz apart are equally coherent
    te = np.array([0.00306, 0.00612, 0.00919])
    # inside the +-163 Hz of the closest pair
    f = np.random.default_rng(26).uniform(-110, 110, 20000)
    ph = wrapped_phase(f, te, noise=0.05, seed=27)
    assert np.array_equal(
        hw.fieldmap_multiecho(ph, te, max_abs_hz=500.0), hw.fieldmap_multiecho(ph, te)
    ), "noise must not choose an alias"
    # inside the +-333 Hz of the closest pair of TE_UNEVEN
    f = np.random.default_rng(28).uniform(-240, 240, 20000)
    err = (
        hw.fieldmap_multiecho(
            wrapped_phase(f, TE_UNEVEN, noise=0.05, seed=29), TE_UNEVEN, max_abs_hz=600.0
        )
        - f
    )
    assert np.max(np.abs(err)) < 60.0, (
        f"{int(np.sum(np.abs(err) > 60))} of {f.size} voxels moved to an alias"
    )


check(
    "fieldmap_multiecho: a generous max_abs_hz does not let noise choose an alias (convention)",
    t_fieldmap_bound_keeps_seed_when_aliases_are_not_separable,
)


def t_fieldmap_zero_magnitude():
    ph = wrapped_phase(np.array([50.0, -80.0, 20.0]), TE_UNEVEN)
    mag = np.ones((3, 4))
    mag[0] = 0.0
    mag[1, :2] = 0.0  # voxel 0 has no signal, voxel 1 only in the last two echoes
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with np.errstate(all="raise"):
            out = hw.fieldmap_multiecho(ph, TE_UNEVEN, mag)
    assert np.all(np.isfinite(out)) and out[0] == 0.0 and abs(out[2] - 20.0) < 1e-6, out
    assert abs(out[1] + 80.0) < 1e-6, out


check(
    "fieldmap_multiecho: zero magnitude gives 0, no NaN and no warning", t_fieldmap_zero_magnitude
)


def t_fieldmap_input_errors():
    assert raises(hw.fieldmap_multiecho, np.zeros((5, 1)), [0.003])  # one echo
    # 4 phase echoes with 3 echo times
    assert raises(hw.fieldmap_multiecho, np.zeros((5, 4)), [0.0015, 0.0035, 0.0055])
    assert raises(hw.fieldmap_multiecho, np.exp(1j * np.zeros((5, 4))), TE_UNEVEN)  # complex input
    assert raises(hw.fieldmap_multiecho, np.zeros((5, 2)), [0.003, 0.003])  # equal echo times


check(
    "fieldmap_multiecho: one echo, a wrong echo count, complex input and equal echo times raise ValueError",
    t_fieldmap_input_errors,
)


def t_fieldmap_sign_convention():
    echoes = np.exp(2j * np.pi * 40.0 * TE_UNEVEN)[None]  # signal exp(+i 2 pi f TE) with f = +40 Hz
    assert abs(hw.fieldmap_multiecho(np.angle(echoes), TE_UNEVEN)[0] - 40.0) < 1e-9
    assert abs(hw.fieldmap_multiecho(np.angle(np.conj(echoes)), TE_UNEVEN)[0] + 40.0) < 1e-9
    teu = np.array([0.0025, 0.005, 0.0075])
    f = np.linspace(-110, 110, 77)
    ph = wrapped_phase(f, teu, noise=0.01, seed=3)
    assert np.array_equal(
        hw.fieldmap_multiecho(ph, teu), hw.fieldmap_multiecho(ph, teu, max_abs_hz=900.0)
    ), "uniform spacing: the bound has no effect"


check(
    "fieldmap_multiecho: f > 0 for a signal exp(+i 2 pi f TE); uniform spacing ignores the bound (convention)",
    t_fieldmap_sign_convention,
)


# ---- receive chain: SNR units, prewhitening, noise covariance ----
def t_snr_units_keyword():
    r = np.random.default_rng(31)
    n = 20000
    # signal 60, SD of one real component 3
    img = 60.0 + 3.0 * (r.normal(size=(1, n)) + 1j * r.normal(size=(1, n)))
    psi_one = np.array([[2 * 3.0**2]])  # E|n|^2
    one = np.ones((1, n))
    assert abs(np.mean(np.abs(hw.roemer_combine(img, one, psi_one, snr_units=True))) - 20.0) < 0.5
    assert abs(np.mean(np.abs(hw.roemer_combine(img, one, psi_one))) - 20.0 / np.sqrt(2)) < 0.5
    cs = hw.roemer_combine(
        noise.reshape(C, 4000, 50), np.repeat(sens[:, None, :], 4000, 1), psi_true, snr_units=True
    )
    assert abs(np.var(cs.real) - 1.0) < 0.02 and abs(np.var(cs.imag) - 1.0) < 0.02, (
        np.var(cs.real),
        np.var(cs.imag),
    )
    assert abs(np.var(comb.real) - 0.5) < 0.01, "default call: complex variance 1, real part 1/2"


check(
    "roemer_combine(snr_units=True): real part of the noise has SD 1; the default keeps complex variance 1",
    t_snr_units_keyword,
)


def t_snr_units_same_as_reconstruction_unit():
    path = os.path.join(HERE, "..", "..", "mri-reconstruction", "scripts")
    if not os.path.isfile(os.path.join(path, "mrfoundry_rawrecon.py")):
        return "mri-reconstruction is not installed next to this skill"
    sys.path.insert(0, path)
    try:
        from mrfoundry_rawrecon import snr_units_image
    finally:
        sys.path.remove(path)
    r = np.random.default_rng(32)
    x = r.normal(size=(C, 6, 7)) + 1j * r.normal(size=(C, 6, 7))
    s = r.normal(size=(C, 6, 7)) + 1j * r.normal(size=(C, 6, 7))
    assert (
        np.max(
            np.abs(
                hw.roemer_combine(x, s, psi_true, snr_units=True)
                - snr_units_image(x, psi_true, sens=s)
            )
        )
        < 1e-9
    )


check(
    "roemer_combine(snr_units=True) equals snr_units_image of mri-reconstruction",
    t_snr_units_same_as_reconstruction_unit,
)


def t_prewhiten_any_dimension():
    r = np.random.default_rng(33)
    p = np.diag([1.0, 4.0, 9.0, 16.0]).astype(complex)
    # ny equals the coil count: matmul takes the wrong axis without an error
    d = r.normal(size=(4, 4, 6))
    # closed form for a diagonal covariance
    want = d / np.array([1.0, 2.0, 3.0, 4.0])[:, None, None]
    assert np.allclose(hw.prewhiten(d, p), want) and not np.allclose(
        hw.prewhitening_matrix(p) @ d, want
    )
    assert np.allclose(hw.noise_covariance(hw.prewhiten(noise, psi)), np.eye(C), atol=1e-10)
    assert raises(hw.prewhiten, d[:3], p) and raises(hw.prewhitening_matrix, np.ones((3, 4)))


check("prewhiten contracts over the coil axis for (C, ny, nx) data", t_prewhiten_any_dimension)


def t_noise_covariance_shape():
    r = np.random.default_rng(34)
    assert raises(hw.noise_covariance, r.normal(size=(64, 4)))  # (samples, coils)
    assert raises(hw.noise_covariance, r.normal(size=(4, 8, 8)))  # 3-D noise


check("noise_covariance raises for (samples, coils) and for 3-D input", t_noise_covariance_shape)


# ---- RF power and SAR over a window ----
PULSE_A, PULSE_N, RASTER, TR = 4e-6, 100, 1e-5, 0.25  # 1 ms rectangular pulse of 4 uT, TR 250 ms


def t_b1_rms_period():
    pulse = np.full(PULSE_N, PULSE_A)
    tau = PULSE_N * RASTER
    want = PULSE_A * np.sqrt(tau / TR)
    assert abs(hw.b1_rms(pulse, RASTER, period_s=TR) - want) < 1e-12 * want
    assert (
        abs(
            hw.b1_rms(pulse, RASTER, window_s=2.5 * TR, period_s=TR)
            - PULSE_A * np.sqrt(3 * tau / (2.5 * TR))
        )
        < 1e-12 * want
    )
    assert abs(hw.b1_rms(pulse, RASTER, window_s=tau / 2, period_s=TR) - PULSE_A) < 1e-12 * PULSE_A
    assert raises(hw.b1_rms, np.full(1000, PULSE_A), RASTER, period_s=0.005)


check("b1_rms(period_s=TR) = A sqrt(tau / TR); windows over the periodic train", t_b1_rms_period)


def t_b1_rms_window_longer_than_waveform_warns():
    pulse = np.full(PULSE_N, PULSE_A)
    val, _, msgs = said(hw.b1_rms, pulse, RASTER, window_s=TR)
    assert val == PULSE_A, "the rms over the array"
    assert len(msgs) == 1 and msgs[0].startswith("WARN") and "0.001 s" in msgs[0], msgs
    assert said(hw.b1_rms, pulse, RASTER, window_s=PULSE_N * RASTER)[2] == [], (
        "a window equal to the array is exact"
    )


check(
    "b1_rms: a window longer than the waveform warns once and names the length used",
    t_b1_rms_window_longer_than_waveform_warns,
)


def t_time_averaged_sar_outside():
    scan = np.full(60, 3.0)
    val, _, msgs = said(hw.time_averaged_sar, scan, 1.0)
    assert val == 3.0 and len(msgs) == 1 and msgs[0].startswith("WARN") and "60 s" in msgs[0], (
        val,
        msgs,
    )
    assert abs(hw.time_averaged_sar(scan, 1.0, outside="zero") - 0.5) < 1e-12
    assert abs(hw.time_averaged_sar(scan, 1.0, outside="repeat") - 3.0) < 1e-12
    burst = np.r_[np.full(5, 8.0), np.zeros(55)]
    assert abs(hw.time_averaged_sar(burst, 1.0, 10.0) - 4.0) < 1e-12
    # one period (40) + one more burst
    assert abs(hw.time_averaged_sar(burst, 1.0, 90.0, outside="repeat") - 80.0 / 90.0) < 1e-12
    # a burst split over the ends
    assert abs(hw.time_averaged_sar(np.roll(burst, -3), 1.0, 10.0, outside="repeat") - 4.0) < 1e-12
    assert raises(hw.time_averaged_sar, scan, 1.0, outside="hold")


check(
    "time_averaged_sar: outside=None warns, 'zero' and 'repeat' match the closed forms",
    t_time_averaged_sar_outside,
)


# ---- nerve stimulation ----
def bipolar():
    """Gradient waveform (T/m) on a 1 us raster: ramps of 150, 300 and 150 samples between plateaus of 0.03."""

    def ramp(a, b, n):
        return np.linspace(a, b, n + 1)[1:]

    return np.r_[
        0.0,
        ramp(0, 0.03, 150),
        np.full(200, 0.03),
        ramp(0.03, -0.03, 300),
        np.full(200, -0.03),
        ramp(-0.03, 0, 150),
        np.zeros(50),
    ]


def t_pns_ripple_min_step():
    g_r = bipolar() + 1e-9 * np.random.default_rng(41).normal(size=bipolar().size)
    ts_r, pk_r = hw.effective_stimulus_duration(g_r, 1e-6, min_step=1e-8)
    assert len(ts_r) == 3 and np.allclose(ts_r, [150e-6, 300e-6, 150e-6], rtol=1e-3), ts_r
    assert len(hw.effective_stimulus_duration(g_r, 1e-6)[0]) > 3, (
        "without min_step the ripple splits the plateaus"
    )


check(
    "effective_stimulus_duration(min_step=...) keeps a ramp with ripple in one segment",
    t_pns_ripple_min_step,
)


def t_pns_mode_error():
    assert raises(hw.iec_dbdt_limit, 1e-3, mode="first_level")


check("iec_dbdt_limit: an unknown mode raises ValueError", t_pns_mode_error)


def t_pns_two_definitions():
    f0, g0, r, rb, c = 1000.0, 0.03, 0.25, 20.0, 0.36e-3
    t = np.arange(0, 2e-3, 1e-7)
    ts_s, pk_s = hw.effective_stimulus_duration(g0 * np.sin(2 * np.pi * f0 * t - np.pi / 2), 1e-7)
    # IEC: 2 G0 / (2 pi f G0)
    assert abs(ts_s[0] - 1 / (np.pi * f0)) < 1e-9 and abs(pk_s[0] - 2 * np.pi * f0 * g0) < 1e-3
    frac_iec = hw.dbdt_at_radius(pk_s[0], r) / hw.iec_dbdt_limit(ts_s[0], "first")
    # |dG| r / (rb (T + c)), T = ts_eff
    assert abs(frac_iec - 2 * g0 * r / (rb * (ts_s[0] + c))) < 1e-9
    # ramp form: T = run duration, rheobase in T/m/s
    frac_ramp = 2 * g0 / (rb / r * (1 / (2 * f0) + c))
    assert (
        frac_iec > frac_ramp
        and abs(frac_iec / frac_ramp - (1 / (2 * f0) + c) / (1 / (np.pi * f0) + c)) < 1e-6
    )


check(
    "PNS: IEC form and ramp form are |dG| r / (rb (T + c)) with T = ts_eff or the run duration (convention)",
    t_pns_two_definitions,
)


# ---- shim currents: limits, reports, input errors ----
def t_shim_max_abs_and_json():
    r = np.random.default_rng(51)
    fld = -sum(c * m for c, m in zip(r.uniform(-1, 1, 8), maps)) + 20.0
    res = hw.shim_currents(field=fld, mask=ball, channel_maps=maps, max_abs=0.3, as_json=True)
    assert np.all(np.abs(res["currents"]) <= 0.3 + 1e-9) and isinstance(res["currents"], list)
    assert json.loads(json.dumps(res))["kkt"]["ok"] is True
    ref = hw.shim_currents(fld, ball, maps, lower=-0.3, upper=0.3)
    assert np.array_equal(ref["currents"], res["currents"])
    assert raises(hw.shim_currents, fld, ball, maps, lower=-1, max_abs=0.3)


check(
    "shim_currents(max_abs=..., as_json=True): symmetric limit, json.dumps works",
    t_shim_max_abs_and_json,
)


def t_shim_one_sided_bound_warns():
    fld = 0.8 * maps[0] - 0.9 * maps[1]  # needs -0.8 A and +0.9 A
    res, _, msgs = said(hw.shim_currents, fld, ball, maps, upper=0.3)
    assert len(msgs) == 1 and msgs[0].startswith("WARN") and "upper" in msgs[0], msgs
    assert res["currents"][0] < -0.3, "the lower side stays open"
    assert said(hw.shim_currents, fld, ball, maps, lower=-0.3, upper=0.3)[2] == []


check("shim_currents: a bound on one side only warns once", t_shim_one_sided_bound_warns)


def t_shim_total_limit_report():
    # X and Y are orthogonal with equal norm over the ball: the answer is the L1-ball projection of (3, 1)
    fld = -(3.0 * maps[0] + 1.0 * maps[1])
    res = hw.shim_currents(
        fld, ball, maps[:2], lower=-10, upper=10, total_abs_limit=2.5, free_offset=False
    )
    assert np.allclose(res["currents"], [2.25, 0.25], atol=1e-6), res["currents"]
    assert (
        res["kkt"]["ok"] is True
        and res["kkt"]["total_limit_active"] is True
        and res["kkt"]["multiplier"] > 0
    )
    A1 = np.stack([m[ball] for m in maps[:2]], 1)
    bad = hw._total_limit_kkt(
        A1, -fld[ball], np.array([2.2, 0.3]), np.full(2, -10.0), np.full(2, 10.0), 2, 2.5
    )
    assert bad["ok"] is False and bad["max_kkt_violation"] > 1e-3, (
        "a feasible point on the limit that is not the optimum must be flagged"
    )
    loose = hw.shim_currents(
        fld, ball, maps[:2], lower=-10, upper=10, total_abs_limit=9.0, free_offset=False
    )
    assert (
        np.allclose(loose["currents"], [3.0, 1.0], atol=1e-6)
        and loose["kkt"]["ok"] is True
        and loose["kkt"]["multiplier"] == 0.0
    )


check(
    "shim_currents(total_abs_limit=...): kkt report is a dict with ok; a non-optimal point is flagged",
    t_shim_total_limit_report,
)


def t_shim_total_limit_needs_zero_in_range():
    fld = -(0.3 * maps[0] + 0.1 * maps[1])
    # a lower bound above 0 on the first channel
    assert raises(
        hw.shim_currents,
        fld,
        ball,
        maps[:2],
        lower=[1.0, 0.0],
        upper=[10, 10],
        total_abs_limit=2.5,
        free_offset=False,
    )


check(
    "shim_currents(total_abs_limit=...): a range that excludes 0 raises",
    t_shim_total_limit_needs_zero_in_range,
)


def t_shim_input_errors():
    fld = 0.5 * maps[2] + 3.0
    # NaN inside the mask
    assert raises(
        hw.shim_currents, np.where(ball, fld, np.nan), np.ones_like(ball), maps, lower=-2, upper=2
    )
    # channel axis last
    assert raises(hw.shim_currents, fld, ball, np.stack(maps, -1), lower=-2, upper=2)
    # masked weights
    assert raises(
        hw.shim_currents, fld, ball, maps, lower=-2, upper=2, weights=np.ones(int(ball.sum()))
    )
    # an empty mask
    assert raises(hw.shim_currents, fld, np.zeros_like(ball), maps, lower=-2, upper=2)


check(
    "shim_currents: NaN in the mask, channel axis last, masked weights, empty mask raise ValueError",
    t_shim_input_errors,
)


def t_shim_delta_currents():
    r = np.random.default_rng(52)
    i_acq = r.uniform(-0.3, 0.3, 8)
    fld = -sum(c * m for c, m in zip(r.uniform(-1, 1, 8), maps)) + 5.0
    res = hw.shim_currents(
        fld + np.tensordot(i_acq, np.array(maps), axes=(0, 0)),
        ball,
        maps,
        lower=-2,
        upper=2,
        current_during_acquisition=i_acq,
    )
    assert np.allclose(res["delta_currents"], res["absolute_currents"] - i_acq) and not np.allclose(
        res["delta_currents"], res["absolute_currents"]
    )
    res0 = hw.shim_currents(fld, ball, maps, lower=-2, upper=2)
    assert np.array_equal(res0["delta_currents"], res0["currents"])


check(
    "shim_currents: delta_currents = absolute_currents - current_during_acquisition",
    t_shim_delta_currents,
)


# ---- limits, harmonics, coil paths, coordinates, receiver noise ----
def t_sar_first_level_local_entries():
    # table of the standard as reproduced in Malik et al. 2015 (Table 1) and Tang & Yamamoto 2023 (Table 2)
    first = hw.iec_sar_limits("first", 1.0)
    assert first["whole_body"] == 4.0 and first["head"] == 3.2 and first["partial_body"] == 4.0
    assert (first["local_head_10g"], first["local_trunk_10g"], first["local_extremities_10g"]) == (
        20.0,
        20.0,
        40.0,
    )
    normal = hw.iec_sar_limits("normal")
    assert (
        normal["local_head_10g"],
        normal["local_trunk_10g"],
        normal["local_extremities_10g"],
    ) == (10.0, 10.0, 20.0)
    assert type(first) is dict and json.loads(json.dumps(first))["local_extremities_10g"] == 40.0


check(
    "iec_sar_limits('first'): local 10-g limits are 20, 20, 40 W/kg, not the normal-mode numbers",
    t_sar_first_level_local_entries,
)


def t_harmonic_order_and_reach():
    assert raises(hw.solid_harmonics, X, Y, Z, order=4)
    v = np.random.default_rng(61).normal(size=(400000, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    top = {
        k: float(np.max(np.abs(t)))
        for k, t in hw.solid_harmonics(v[:, 0], v[:, 1], v[:, 2], order=3, r0=1.0).items()
    }
    want = {
        "Z0": 1,
        "X": 1,
        "Y": 1,
        "Z": 1,
        "Z2": 1,
        "X2-Y2": 1,
        "Z3": 1,
        "X3": 1,
        "Y3": 1,
        "ZX": 0.5,
        "ZY": 0.5,
        "XY": 0.5,
        "Z2X": np.sqrt(4 / 15) * 8 / 3,
        "Z2Y": np.sqrt(4 / 15) * 8 / 3,
        "Z(X2-Y2)": 2 / (3 * np.sqrt(3)),
        "ZXY": 1 / (3 * np.sqrt(3)),
    }
    assert all(abs(top[k] - want[k]) < 2e-3 for k in want), top
    assert (
        abs(hw.solid_harmonics(0.0, 0.0, 0.07, 2, r0=0.07)["Z2"] - 1.0) < 1e-12
        and abs(hw.solid_harmonics(0.07, 0.0, 0.0, 2, r0=0.07)["X2-Y2"] - 1.0) < 1e-12
    )


check(
    "solid_harmonics: order 4 raises; reach of each term on the sphere r = r0 as the docstring states",
    t_harmonic_order_and_reach,
)


def t_circle_path_normal():
    zz = np.linspace(-0.15, 0.15, 7)
    bx = hw.biot_savart(
        np.stack([zz, 0 * zz, 0 * zz], -1),
        hw.circle_path(0.08, 720, normal=(1, 0, 0)),
        current=2.0,
    )
    want = hw.loop_bz_on_axis(0.08, zz, current=2.0)
    assert (
        np.max(np.abs(bx[:, 0] - want) / want) < 1e-4
        and np.max(np.abs(bx[:, 1:])) < 1e-12 * want.max() + 1e-15
    )
    nrm = np.array([1.0, 1.0, 1.0]) / np.sqrt(3)
    c0 = np.array([0.01, -0.02, 0.03])
    # 0.06 m beyond the loop plane
    b_ob = hw.biot_savart(
        c0 + 0.11 * nrm,
        hw.circle_path(0.08, 720, center=c0, z=0.05, normal=(2, 2, 2)),
        current=1.0,
    )
    assert (
        abs(b_ob @ nrm - hw.loop_bz_on_axis(0.08, 0.06)) < 1e-4 * hw.loop_bz_on_axis(0.08, 0.06)
        and np.linalg.norm(b_ob - (b_ob @ nrm) * nrm) < 1e-12
    )
    tt = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    assert np.array_equal(
        hw.circle_path(0.08, 16, center=(0.01, 0.02, 0.03), z=0.04),
        np.stack([0.01 + 0.08 * np.cos(tt), 0.02 + 0.08 * np.sin(tt), np.full(16, 0.07)], -1),
    )


check(
    "circle_path(normal=...): on-axis field of a loop about x and about an oblique axis",
    t_circle_path_normal,
)


def t_world_coords_frame():
    ras = hw.voxel_world_coords(aff, (4, 5, 6), frame="RAS")
    lps = hw.voxel_world_coords(aff, (4, 5, 6), frame="LPS")
    assert (
        np.array_equal(lps[0], -ras[0])
        and np.array_equal(lps[1], -ras[1])
        and np.array_equal(lps[2], ras[2])
    )
    # quarter turn about z
    rot = hw.voxel_world_coords(
        aff, (4, 5, 6), frame="RAS", rotation=[[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    )
    assert (
        np.allclose(rot[0], -ras[1]) and np.allclose(rot[1], ras[0]) and np.allclose(rot[2], ras[2])
    )
    assert raises(hw.voxel_world_coords, aff, (4, 5, 6), frame="scanner")


check("voxel_world_coords(frame='LPS', rotation=...)", t_world_coords_frame)


def t_receiver_noise():
    # 0.895 nV
    assert (
        abs(hw.thermal_noise_vrms(50.0, 290.0, 1.0) - np.sqrt(4 * 1.380649e-23 * 290.0 * 50.0))
        < 1e-22
    )
    assert abs(hw.thermal_noise_vrms(50.0, 290.0, 1.0) - 0.895e-9) < 1e-12
    f_two = 10**0.1 + (10**1.0 - 1) / 10**2.0  # preamplifier 20 dB / 1 dB, then a 10 dB stage
    assert abs(hw.cascade_noise_figure([20.0, 30.0], [1.0, 10.0]) - 10 * np.log10(f_two)) < 1e-12
    # 1 dB loss before the preamplifier adds 1 dB
    assert abs(hw.cascade_noise_figure([-1.0, 25.0], [1.0, 0.5]) - 1.5) < 1e-12
    assert raises(hw.cascade_noise_figure, [20.0], [1.0, 2.0])


check("thermal_noise_vrms and cascade_noise_figure against the closed forms", t_receiver_noise)


def t_energy_slew_rss():
    assert abs(hw.rf_energy(np.full(100, 5e-6), 1e-5) - 25e-12 * 1e-3) < 1e-24
    assert np.allclose(hw.slew_rate(np.array([0.0, 0.01, 0.03]), 1e-4), [100.0, 200.0])
    assert np.allclose(hw.rss_combine(np.array([[3.0, 0.0], [4.0j, 2.0]])), [5.0, 2.0])


check("rf_energy, slew_rate, rss_combine against closed forms", t_energy_slew_rss)


def t_every_public_helper_is_called_and_described():
    path = os.path.join(HERE, "mrfoundry_hwlib.py")
    funcs = [
        n
        for n in ast.parse(open(path).read()).body
        if isinstance(n, ast.FunctionDef) and not n.name.startswith("_")
    ]
    own = open(os.path.abspath(__file__)).read()
    missing = [n.name for n in funcs if not re.search(r"\b%s\(" % re.escape(n.name), own)]
    assert not missing, f"public helpers never called in this test: {missing}"
    undescribed = [
        (n.name, a.arg)
        for n in funcs
        for a in n.args.args + n.args.kwonlyargs
        if not re.search(
            r"(?<![A-Za-z0-9_])%s(?![A-Za-z0-9_])" % re.escape(a.arg), ast.get_docstring(n) or ""
        )
    ]
    assert not undescribed, f"arguments that the docstring does not name: {undescribed}"
    out = subprocess.run(
        [sys.executable, "-I", "-B", path, "--api", "fieldmap_multiecho"],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert (
        out.returncode == 0
        and "phase(TE) = phi0 + 2 pi f TE" in out.stdout
        and "phase_sign=+1" in out.stdout
    ), out.stdout[:200]


check(
    "every public helper is called in this test and names each of its arguments in its docstring; --api NAME prints the contract",
    t_every_public_helper_is_called_and_described,
)

if _failed:
    print("%d test(s) FAILED" % len(_failed))
    sys.exit(1)
print("all hardware helper tests passed")
