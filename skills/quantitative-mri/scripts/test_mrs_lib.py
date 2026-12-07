#!/usr/bin/env python3
"""Tests for mrs_lib (python test_mrs_lib.py, about 15 s). Synthetic singlet/multiplet basis at textbook shifts.

The simulated voxels are built here from closed forms (lines, decays, coil factors, eddy-current phase) and share no
code with the helpers. Prints one PASS or FAIL line per test and exits non-zero on any FAIL."""

import os
import subprocess
import sys
import warnings

import numpy as np
import scipy.optimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _testkit import raises, run_tests
from mrs_lib import (
    basis_from_peaks,
    combine_coils,
    eddy_current_correction,
    lcm_fit,
    ppm_axis,
    preprocess_svs,
    relaxation_attenuation,
    spectral_registration,
    spectrum,
    water_amplitude,
    water_referenced_concentration,
)

rng = np.random.default_rng(3)
n, dwell, f0, carrier = 2048, 2.5e-4, 123.2e6, 4.7
t = np.arange(n) * dwell


def lines(peaks, decay=2 * np.pi * 1.0):
    """peaks: list of (ppm, protons). Basis = 1 mmol/L, all protons, intrinsic Lorentzian decay."""
    fid = sum(nh * np.exp(2j * np.pi * (d - carrier) * f0 * 1e-6 * t) for d, nh in peaks)
    return fid * np.exp(-decay * t)


basis = {
    "NAA": lines([(2.01, 3), (2.49, 1), (2.67, 1)]),
    "Cr": lines([(3.03, 3), (3.92, 2)]),
    "Cho": lines([(3.20, 9), (3.53, 2)]),
    "mI": lines([(3.53, 2), (3.61, 2), (4.06, 1), (3.27, 1)]),
    "Glu": lines([(2.04, 1), (2.12, 1), (2.34, 2), (3.74, 1)]),
    "MM": lines([(0.9, 3), (1.3, 3), (2.0, 2)], decay=60),
}
protons = {"NAA": 5, "Cr": 5, "Cho": 11, "mI": 6, "Glu": 5}  # proton counts of the lines above

# simulate a voxel: tissue fractions, relaxation, broadening, drift, phase jitter, residual water, noise, scale factors
TR, TE = 2.0, 0.03
conc_tissue = {"NAA": 11.0, "Cr": 7.5, "Cho": 1.8, "mI": 5.5, "Glu": 9.0}
frac = {"gm": 0.5, "wm": 0.35, "csf": 0.15}
wc = {"gm": 43300.0, "wm": 35880.0, "csf": 55556.0}
rel_w = {
    "gm": relaxation_attenuation(TR, TE, 1.82, 0.10),
    "wm": relaxation_attenuation(TR, TE, 1.08, 0.07),
    "csf": relaxation_attenuation(TR, TE, 4.16, 0.50),
}
rel_m = relaxation_attenuation(TR, TE, 1.4, 0.25)
tissue = frac["gm"] + frac["wm"]
broad = np.exp(-2 * np.pi * 2.0 * t - (2 * np.pi * 2.5) ** 2 * t**2 / 4)
clean = (
    sum(conc_tissue[k] * tissue * rel_m * basis[k] for k in conc_tissue) * broad
    + 2.0 * basis["MM"] * broad
)
# residual water
clean = clean + 3000.0 * np.exp(2j * np.pi * (4.68 - carrier) * f0 * 1e-6 * t) * np.exp(-40 * t)
w_true = 2 * sum(frac[c] * wc[c] * rel_w[c] for c in frac)  # time-zero water signal of the voxel
water = w_true * np.exp(-2 * np.pi * 1.0 * t) * broad
sc_m, sc_w, ntr = 3.7e-3, 2.1e-5, 32


def transients(x, sc, k, noise):
    out = []
    for _ in range(k):
        df, ph = rng.normal(0, 3.0), rng.normal(0, 0.3)
        out.append(
            sc
            * (
                x * np.exp(1j * (2 * np.pi * df * t + ph))
                + noise * (rng.normal(size=n) + 1j * rng.normal(size=n))
            )
        )
    return np.array(out)


met = transients(clean, sc_m, ntr, 6.0)
wat = transients(water, sc_w, 4, 6.0)

# the chain on one channel: align, average, fit, reference to water
met_al, dfs, _ = spectral_registration(met / sc_m, dwell)
fit = lcm_fit(met_al.mean(0), basis, dwell, f0, carrier)
wamp = water_amplitude(spectral_registration(wat / sc_w, dwell)[0].mean(0), dwell)
est = {
    k: water_referenced_concentration(fit["amplitudes"][k], wamp, rel_m, frac, wc, rel_w)
    for k in conc_tissue
}

# a second acquisition of the same voxel: 9 coils, 32 metabolite and 2 water transients, frequency drift, phase jitter.
# Coil magnitudes (a factor 12 between the weakest and the strongest), phases, noise levels, the two eddy-current
# amplitudes and the scale factors come from the seeded generator. The same eddy-current phase is on metabolite and
# water transients: a frequency offset of 12 to 18 Hz decaying in 0.12 s plus one of 30 to 60 Hz decaying in 0.004 s
rng2 = np.random.default_rng(2)
n_coils = 9
u = rng2.uniform(size=n_coils)
u = (u - u.min()) / (u.max() - u.min())
coil = 0.6 * 12.0 ** (-u) * np.exp(1j * rng2.uniform(-np.pi, np.pi, n_coils))
coil_sd = 1.8 * np.exp(rng2.normal(0.0, 0.4, n_coils))
ec_hz = (rng2.uniform(12.0, 18.0), rng2.uniform(30.0, 60.0))
ec_tau = (0.12, 0.004)
phi_ec = 2 * np.pi * sum(a * tau * (1 - np.exp(-t / tau)) for a, tau in zip(ec_hz, ec_tau))
# phi_ec[-1] in rad: total change of the eddy-current phase
assert np.abs(coil).max() / np.abs(coil).min() > 10 and phi_ec[-1] > 3.5


def cnoise(shape):
    return rng2.normal(size=shape) + 1j * rng2.normal(size=shape)


def acquire(x, k, drift_hz):
    out = np.empty((k, len(coil), n), complex)
    for i in range(k):
        df, ph = drift_hz * i / max(k - 1, 1) + rng2.normal(0, 1.0), rng2.normal(0, 0.3)
        signal = x * np.exp(1j * (phi_ec + 2 * np.pi * df * t + ph))
        out[i] = coil[:, None] * signal[None] + coil_sd[:, None] * cnoise((len(coil), n))
    return out


sc_m2, sc_w2 = 10.0 ** rng2.uniform(-3, -2), 10.0 ** rng2.uniform(-5, -4)
met_c = sc_m2 * acquire(clean, 32, 8.0)
wat_c = sc_w2 * acquire(water, 2, 1.0)


def pct(e):
    return ", ".join(f"{k} {v:+.1%}" for k, v in e.items())


def weighted_line(k, w, y):
    """Offset and slope of the straight line through y(k), by weighted normal equations."""
    A = np.stack([np.ones(len(k)), k], 1) * w[:, None]
    return np.linalg.lstsq(A, y * w, rcond=None)[0]


def t_ppm_axis():
    """ppm_axis/spectrum put a +delta resonance at +delta ppm"""
    sp = np.abs(spectrum(basis["NAA"]))
    ax = ppm_axis(n, dwell, f0, carrier)
    assert abs(ax[np.argmax(sp)] - 2.01) < 0.01


def t_water_referenced_concentrations():
    """one channel: aligned, averaged, fitted and referenced to water, every concentration is within 6 %"""
    assert np.std(np.diff(dfs)) > 1.0  # drift was present and estimated
    err = {k: est[k] / conc_tissue[k] - 1 for k in conc_tissue}
    assert all(abs(e) < 0.06 for e in err.values()), err
    return "aligned, fitted and water-referenced concentrations: " + pct(err)


def t_common_scaling_errors():
    """stored scale factors left in, or CSF counted as metabolite tissue, give large errors (shown)"""
    bad = water_referenced_concentration(
        fit["amplitudes"]["NAA"] * sc_m, wamp * sc_w, rel_m, frac, wc, rel_w
    )
    assert abs(bad / conc_tissue["NAA"] - 1) > 0.5
    vox = water_referenced_concentration(
        fit["amplitudes"]["NAA"],
        wamp,
        rel_m,
        frac,
        wc,
        rel_w,
        metabolite_compartments=("gm", "wm", "csf"),
    )
    assert abs(vox / est["NAA"] - tissue) < 1e-9


# ---- Coil combination, eddy-current correction, the chain in one call, basis builder, unit and window guards.
def t_registration_shape():
    """spectral_registration rejects coil arrays"""
    assert raises(lambda: spectral_registration(met_c, dwell), "combine_coils"), (
        "a coil array must raise a ValueError that names combine_coils"
    )
    assert raises(lambda: spectral_registration(met[0], dwell), "n_transients"), (
        "a single FID must raise a ValueError that names the shape"
    )
    return "a [n_transients, n_coils, n_points] array raises ValueError naming combine_coils"


def t_combine_coils():
    """combine_coils reaches the matched-filter SNR with one weight set for both series"""

    def sd_real(z):
        return np.std(np.r_[z.real.ravel(), z.imag.ravel()])

    matched = np.sqrt(np.sum(np.abs(coil) ** 2 / coil_sd**2))  # closed form: matched filter
    noise = coil_sd[:, None] * cnoise((64, len(coil), n))
    cn, _, w = combine_coils(noise, wat_c / sc_w2)  # weights from the noisy water reference
    snr = abs(w @ coil) / sd_real(cn)
    assert abs(snr / matched - 1) < 0.02, (
        f"combined SNR {snr:.4f} against the matched filter {matched:.4f}"
    )
    assert snr > np.max(np.abs(coil) / coil_sd), "combined SNR below the best coil"
    plain = abs(coil.mean()) / (np.sqrt(np.sum(coil_sd**2)) / len(coil))  # unphased mean over coils
    cm, cw, w2 = combine_coils(met_c / sc_m2, wat_c / sc_w2)
    assert (
        np.allclose(cm, np.einsum("c,kct->kt", w2, met_c / sc_m2), rtol=1e-12, atol=0)
        and abs(np.sum(np.abs(w2) ** 2) - 1) < 1e-12
    )
    assert abs(np.angle(cw.mean(0)[0])) < 1e-9, "combined mean water must start real and positive"
    # noiseless: one weight set for both
    c1, c2, _ = combine_coils(coil[:, None] * clean[None], coil[:, None] * water[None])
    ratio = np.max(np.abs(c1[:400] / c2[:400] / (clean[:400] / water[:400]) - 1))
    assert ratio < 1e-9, f"metabolite-to-water ratio changed by {ratio:.2e}"
    w3 = combine_coils(met_c / sc_m2, wat_c / sc_w2, noise_sd=coil_sd)[2]
    ideal = np.conj(coil) / coil_sd**2
    assert abs(np.vdot(ideal, w3)) / np.linalg.norm(ideal) > 0.999, (
        "weights with given noise_sd differ from conj(h) / sd^2"
    )
    # noise correlated between coils (coefficient 0.4): whitening with the known covariance first gives the optimum
    L = np.linalg.cholesky(np.diag(coil_sd) @ (1.2 * np.eye(n_coils) + 0.8) @ np.diag(coil_sd))
    Li = np.linalg.inv(L)  # psi = E[n n^H] = L L^H
    corr = np.einsum("cd,kdt->kct", L, cnoise((64, n_coils, n)) / np.sqrt(2))
    wat_k = coil[:, None] * water[None] + L @ cnoise((n_coils, n)) / np.sqrt(2)
    cn_w, _, w_w = combine_coils(np.einsum("cd,kdt->kct", Li, corr), Li @ wat_k)
    cn_u, _, w_u = combine_coils(corr, wat_k)
    snr_w, snr_u = abs(w_w @ (Li @ coil)) / sd_real(cn_w), abs(w_u @ coil) / sd_real(cn_u)
    # closed form: sqrt(2 h^H psi^-1 h)
    optimum = np.sqrt(2 * np.real(np.conj(coil) @ np.linalg.solve(L @ L.conj().T, coil)))
    assert abs(snr_w / optimum - 1) < 0.02 and np.max(np.abs(coil) / coil_sd) < snr_u < snr_w, (
        snr_w,
        snr_u,
        optimum,
    )
    return (
        f"SNR {snr / matched:.3f} of the matched filter (unphased mean: {plain / matched:.2f}); metabolite/water ratio kept to {ratio:.0e}; "
        f"correlated noise: {snr_u / optimum:.2f} of the optimum as is, {snr_w / optimum:.3f} after whitening"
    )


def t_eddy_closed_form():
    """eddy_current_correction removes a two-time-constant phase"""

    def rel(a, b):
        return np.sqrt(np.sum(np.abs(a - b) ** 2) / np.sum(np.abs(b) ** 2))

    def peak_hz(z):
        return np.fft.fftfreq(n, dwell)[np.argmax(np.abs(np.fft.fft(z)))]

    # receiver phase, -3 Hz offset, eddy currents
    true_phase = 0.8 - 2 * np.pi * 3.0 * t + phi_ec
    common = np.exp(1j * true_phase)
    x = clean * common
    w = water * common + 3.0 * cnoise(n)
    xc, wcorr, info = eddy_current_correction(x, w, remove_linear=True)
    # the error of the eddy-current phase alone, and of the corrected FID
    before, after = rel(x * np.exp(-1j * (0.8 - 2 * np.pi * 3.0 * t)), clean), rel(xc, clean)
    assert after < 0.02 and before > 0.5, (after, before)
    m = info["n_points"]
    k = np.arange(n)
    c = weighted_line(k[:m], water[:m].real, true_phase[:m])
    ec = true_phase[:m] - c[0] - c[1] * k[:m]
    # closed form of the phase term
    term = np.sqrt(np.sum(water[:m].real ** 2 * ec**2) / np.sum(water[:m].real ** 2))
    assert (
        abs(info["phase_term_rad"] / term - 1) < 0.02
        and abs(info["slope_rad_per_point"] / c[1] - 1) < 0.02
    ), (info, term, c)
    assert np.max(np.abs(np.angle(wcorr[:m]))) < 1e-9, (
        "remove_linear=True must leave the water with zero phase"
    )
    xk, wk, info_k = eddy_current_correction(x, w)  # default: the straight line stays
    d = np.unwrap(np.angle(xk[:m] * np.conj(xc[:m])))
    line = np.polyfit(k[:m], d, 1)
    assert np.max(np.abs(d - np.polyval(line, k[:m]))) < 1e-6 and abs(line[0] / c[1] - 1) < 0.02, (
        "the two settings must differ by a straight-line phase"
    )
    flat = eddy_current_correction(clean * np.exp(0.8j), water * np.exp(0.8j) + 3.0 * cnoise(n))[2][
        "phase_term_rad"
    ]
    assert flat < 0.01 < 0.2 < info["phase_term_rad"], (flat, info["phase_term_rad"])
    assert raises(lambda: eddy_current_correction(x, 3.0 * cnoise(n)), "snr"), (
        "a water reference at the noise level must raise"
    )
    # receiver 90 Hz below the water line: the default leaves a line where ppm_axis puts it (up to the eddy-current
    # shift, which is below the amplitude of the slow term), remove_linear=True moves it by the water offset
    one = 50.0 * np.exp(-2j * np.pi * 200.0 * t - t / 0.05 + 1j * phi_ec)
    w90 = water * np.exp(2j * np.pi * 90.0 * t + 1j * phi_ec) + 3.0 * cnoise(n)
    kept, moved = (
        peak_hz(eddy_current_correction(one, w90)[0]),
        peak_hz(eddy_current_correction(one, w90, remove_linear=True)[0]),
    )
    assert abs(kept + 200.0) < ec_hz[0] and abs(moved + 290.0) < 3.0, (kept, moved, ec_hz)
    return (
        f"FID error {before:.2f} before and {after:.4f} after; phase term {info['phase_term_rad']:.3f} rad (closed form {term:.3f}), "
        f"{flat:.4f} rad without eddy currents; a line at -200 Hz stays at {kept:.0f} Hz with the receiver 90 Hz off water"
    )


def t_chain_multicoil():
    """preprocess_svs -> lcm_fit -> water reference on 9 coils with drift and eddy currents"""
    mf, wf, info = preprocess_svs(met_c / sc_m2, wat_c / sc_w2, dwell)
    fit_c = lcm_fit(mf, basis, dwell, f0, carrier, restarts=2)
    wamp_c = water_amplitude(wf, dwell)
    e = {
        k: water_referenced_concentration(
            fit_c["amplitudes"][k],
            wamp_c,
            rel_m,
            frac,
            wc,
            rel_w,
            basis_protons=fit_c["basis_protons"][k],
            metabolite_protons=protons[k],
        )
        / conc_tissue[k]
        - 1
        for k in conc_tissue
    }
    assert all(abs(v) < 0.06 for v in e.values()) and fit_c["converged"] is True, e
    drift = np.polyfit(np.arange(32), info["metab_shift_hz"], 1)[0] * 31
    assert (
        abs(drift - 8.0) < 2.0
        and abs(info["phase_term_rad"] - 0.32) < 0.03
        and info["weights"].shape == (n_coils,)
    ), (drift, info["phase_term_rad"])
    # the same data without the eddy-current step (coils combined, aligned, averaged): the lineshape is not in the basis
    cm, cw, _ = combine_coils(met_c / sc_m2, wat_c / sc_w2)
    m0 = spectral_registration(cm, dwell)[0].mean(0)
    w0 = spectral_registration(cw, dwell)[0].mean(0)
    fit_0 = lcm_fit(m0, basis, dwell, f0, carrier, restarts=2)
    e0 = {
        k: water_referenced_concentration(
            fit_0["amplitudes"][k], water_amplitude(w0, dwell), rel_m, frac, wc, rel_w
        )
        / conc_tissue[k]
        - 1
        for k in conc_tissue
    }
    assert e0["Cho"] < -0.10, e0
    return f"{pct(e)} (drift {drift:.1f} Hz, phase term {info['phase_term_rad']:.2f} rad); without the eddy-current step: {pct(e0)}"


def t_restarts():
    """lcm_fit(restarts=2) tests convergence"""
    again = lcm_fit(met_al.mean(0), basis, dwell, f0, carrier, restarts=2)
    assert (
        again["converged"] is True
        and fit["converged"] is None
        and again["cost"] <= fit["cost"] * (1 + 1e-9)
    ), (again["cost"], fit["cost"])
    worst = max(abs(again["amplitudes"][k] / fit["amplitudes"][k] - 1) for k in conc_tissue)
    assert worst < 0.01, worst  # the single run of the fixture had reached the minimum
    return f"restarts=2 confirms the minimum of the first fit (cost ratio {again['cost'] / fit['cost']:.6f}, amplitudes within {worst:.1e})"


def t_basis_from_peaks():
    """basis_from_peaks and the proton-count check"""
    b, p = basis_from_peaks(
        {
            "Cho": [(3.20, 9), (3.53, 2)],
            "Cr": [(3.03, 3), (3.92, 2)],
            "doublet": [(1.30, 1.5), (1.36, 1.5)],
        },
        n,
        dwell,
        f0,
        carrier,
        linewidth_hz=2.0,
    )
    assert abs(abs(b["doublet"][0]) - 3) < 1e-12 and p == {
        "Cho": 11.0,
        "Cr": 5.0,
        "doublet": 3.0,
    }, p
    assert np.allclose(b["Cho"], basis["Cho"], rtol=1e-10, atol=1e-10) and np.allclose(
        b["Cr"], basis["Cr"], rtol=1e-10, atol=1e-10
    )
    assert raises(
        lambda: basis_from_peaks({"x": [(3.0, "3")]}, n, dwell, f0, carrier), "number of protons"
    ), "a string must raise"
    assert raises(
        lambda: basis_from_peaks({"x": [(3.0, None)]}, n, dwell, f0, carrier), "number of protons"
    )
    assert raises(
        lambda: basis_from_peaks({"x": [(3.0, 3)]}, n, dwell * 1e3, f0, carrier), "dwell_s"
    )
    assert all(abs(fit["basis_protons"][k] - protons[k]) < 1e-9 for k in protons), fit[
        "basis_protons"
    ]
    args = (fit["amplitudes"]["Cho"], wamp, rel_m, frac, wc, rel_w)
    assert raises(
        lambda: water_referenced_concentration(*args, basis_protons=2, metabolite_protons=5),
        "protons",
    )
    assert (
        water_referenced_concentration(
            *args, basis_protons=fit["basis_protons"]["Cho"], metabolite_protons=11
        )
        == est["Cho"]
    )
    return "the two lines of a doublet (1.5 + 1.5) give |FID(0)| = 3; a string for the count raises; a basis of 2 protons for a metabolite of 5 raises"


def t_water_noise_floor():
    """water_amplitude stops before the noise floor"""
    # linewidths (FWHM) in Hz; amplitude 300 x noise SD
    fids = {
        lw: 300.0 * np.exp(0.6j + 2j * np.pi * 2.0 * t - np.pi * lw * t) + cnoise(n)
        for lw in (12.0, 20.0)
    }
    e = {lw: water_amplitude(fid, dwell) / 300.0 - 1 for lw, fid in fids.items()}
    assert all(abs(v) < 0.03 for v in e.values()), (
        "time-zero amplitude against the truth: "
        + ", ".join(f"{lw:.0f} Hz linewidth {v:+.1%}" for lw, v in e.items())
    )
    out = []
    for lw, fid in fids.items():
        amp, info = water_amplitude(fid, dwell, return_info=True)
        assert (
            amp / 300.0 - 1 == e[lw] and info["n_points"] < 400 and abs(info["noise_sd"] - 1) < 0.15
        ), (lw, amp, info)
        out.append(f"{lw:.0f} Hz {e[lw]:+.1%} from {info['n_points']} samples")
    # high SNR: the fit of ln|FID| over the whole window, 2 to 150 ms
    k = (t >= 0.002) & (t <= 0.15)
    s = np.abs(spectral_registration(wat / sc_w, dwell)[0].mean(0))
    ref = np.exp(
        np.linalg.lstsq(
            np.stack([np.ones(k.sum()), -t[k], -(t[k] ** 2)], 1), np.log(s[k]), rcond=None
        )[0][0]
    )
    assert abs(wamp / ref - 1) < 1e-12 and abs(wamp / w_true - 1) < 0.001, (wamp, ref, w_true)
    return (
        "water at the noise floor inside the window: "
        + ", ".join(out)
        + "; the high-SNR case is unchanged"
    )


def t_windows_and_units():
    """window and unit guards"""
    fid = 1e5 * np.exp(-10 * t)
    assert raises(lambda: water_amplitude(fid, dwell * 1e3), "window"), (
        "dwell_s in ms leaves the fit window without samples and must raise"
    )
    assert raises(lambda: spectral_registration(np.tile(fid, (4, 1)), dwell * 1e3), "t_max")
    assert abs(water_amplitude(fid, dwell) / 1e5 - 1) < 1e-6
    assert raises(
        lambda: water_referenced_concentration(
            1.0, wamp, rel_m, frac, {c: v / 55510.0 for c, v in wc.items()}, rel_w
        ),
        "mmol",
    )
    assert raises(lambda: lcm_fit(met_al.mean(0), basis, dwell, f0 * 1e-6, carrier), "f0_hz")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        # CSF left out: the fractions sum to 0.85
        water_referenced_concentration(1.0, wamp, rel_m, {"gm": 0.5, "wm": 0.35}, wc, rel_w)
        water_referenced_concentration(1.0, wamp, rel_m, frac, wc, rel_w)
        water_referenced_concentration(
            1.0, wamp, rel_m, {c: 100 * v for c, v in frac.items()}, wc, rel_w
        )
    assert len(caught) == 1 and "sum" in str(caught[0].message), [str(c.message) for c in caught]
    return "empty windows, water content as a fraction and f0 in MHz raise; fractions summing to 0.85 warn"


def t_relaxation_warns():
    """relaxation_attenuation warns on extreme ratios and keeps its value"""

    def call(*a):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            return relaxation_attenuation(*a), [str(c.message) for c in caught]

    def closed_form(tr, te, t1, t2):
        return (1 - np.exp(-tr / t1)) * np.exp(-te / t2)

    cases = {
        "te in ms": (2.0, 30.0, 1.4, 0.25),
        "tr in ms": (2000.0, 0.03, 1.4, 0.25),
        "doped phantom, T1 40 ms at TR 10 s": (10.0, 0.03, 0.04, 0.03),
        "short-T2 pool, T2 1 ms at TE 30 ms": (2.0, 0.03, 1.4, 0.001),
    }
    for name, a in cases.items():
        v, said = call(*a)
        assert (
            len(said) == 1
            and "same time unit" in said[0]
            and "te/t2" in said[0]
            and "tr/t1" in said[0]
        ), f"{name} must give one warning that names both ratios, got {said}"
        assert v == closed_form(*a), f"{name}: returned {v}, the closed form is {closed_form(*a)}"
    # both ratios: one warning each
    v, said = call(2000.0, 30.0, 1.4, 0.25)
    assert len(said) == 2 and v == closed_form(2000.0, 30.0, 1.4, 0.25), said
    # seconds, fully relaxed, all ms
    for a in ((TR, TE, 1.4, 0.25), (np.inf, TE, 1.4, 0.25), (2000.0, 30.0, 1400.0, 250.0)):
        v, said = call(*a)
        assert said == [] and v == closed_form(*a), (a, said)
    return "te/t2 > 15 and tr/t1 > 200 warn once each and the value stays (1 - exp(-tr/t1)) exp(-te/t2); consistent units and tr = inf are silent"


def t_stalled_search():
    """lcm_fit warns when its search stops short of a minimum"""
    real = scipy.optimize.minimize

    def five(fun, x0, **kw):  # the search of lcm_fit, stopped after 5 iterations
        return real(fun, x0, **dict(kw, options=dict(kw["options"], maxiter=5)))

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        scipy.optimize.minimize = five
        try:
            short = lcm_fit(met_al.mean(0), basis, dwell, f0, carrier)
        finally:
            scipy.optimize.minimize = real
        said = [str(c.message) for c in caught]
        full = lcm_fit(met_al.mean(0), basis, dwell, f0, carrier)  # the fit of the fixture again
        said_full = [str(c.message) for c in caught][len(said) :]
    assert (
        short.get("converged", "no such key") is False
        and len(said) == 1
        and "restarts=2" in said[0]
        and "fit['converged']" in said[0]
    ), (
        f"a search stopped short of the minimum must give converged False and one warning naming restarts=2: converged {short.get('converged', 'no such key')}, warnings {said}"
    )
    assert short["cost"] > 1.01 * fit["cost"], (short["cost"], fit["cost"])
    assert (
        said_full == []
        and full["converged"] is None
        and full["cost"] == fit["cost"]
        and full["amplitudes"] == fit["amplitudes"]
    ), said_full
    return f"stopped after 5 iterations (cost {short['cost'] / fit['cost']:.2f} of the minimum): converged False and a warning; the full search is silent and unchanged"


def t_molal():
    """unit='molal' is per kg of tissue water"""
    args = (fit["amplitudes"]["NAA"], wamp, rel_m, frac, wc, rel_w)
    molar = water_referenced_concentration(*args)
    molal = water_referenced_concentration(*args, unit="molal")
    # of GM + WM
    kg_water_per_litre = (frac["gm"] * wc["gm"] + frac["wm"] * wc["wm"]) / 55510.0 / tissue
    assert (
        molar == est["NAA"]
        and abs(molal / molar * kg_water_per_litre - 1) < 1e-12
        and raises(lambda: water_referenced_concentration(*args, unit="mM"), "unit")
    )
    return f"molal = molar / {kg_water_per_litre:.3f} kg of tissue water per litre of tissue"


def t_api():
    """--api prints the contract of every helper"""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mrs_lib.py")

    def api(*name):
        command = [sys.executable, "-I", "-B", path, "--api", *name]
        return subprocess.run(command, capture_output=True, text=True).stdout

    helpers = (
        "preprocess_svs",
        "combine_coils",
        "eddy_current_correction",
        "basis_from_peaks",
        "lcm_fit",
        "water_amplitude",
        "relaxation_attenuation",
        "water_referenced_concentration",
        "spectral_registration",
        "ppm_axis",
        "spectrum",
    )
    listing = api()
    for name in helpers:
        out = api(name)
        assert (
            out.startswith(name + "(")
            and "[not described" not in out
            and "[more:" not in out
            and (name + "(") in listing
        ), f"--api {name} starts with: {out.splitlines()[0] if out else out!r}"
    assert len(listing) < 10000
    return f"--api describes every argument of {len(helpers)} helpers in {len(listing)} characters"


if __name__ == "__main__":
    run_tests(
        [
            t_ppm_axis,
            t_water_referenced_concentrations,
            t_common_scaling_errors,
            t_registration_shape,
            t_combine_coils,
            t_eddy_closed_form,
            t_chain_multicoil,
            t_restarts,
            t_basis_from_peaks,
            t_water_noise_floor,
            t_windows_and_units,
            t_relaxation_warns,
            t_stalled_search,
            t_molal,
            t_api,
        ],
        "all mrs_lib tests passed",
    )
