"""Tests for qmri_fit (python test_qmri_fit.py, about 10 s). Worked examples of every helper; times in seconds.
Prints one PASS or FAIL line per test and exits non-zero on any FAIL."""

import functools
import os
import re
import subprocess
import sys
import tracemalloc
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _testkit import raises, run_tests
from qmri_fit import (
    asl_cbf_pasl,
    asl_cbf_pcasl,
    asl_effective_efficiency,
    asl_gkm_pcasl,
    asl_pairs_by_delay,
    bssfp_signal,
    conv_exp_pwlinear,
    epg_cpmg,
    epg_t2_dictionary,
    ernst_signal,
    fit_asl_multidelay,
    fit_dictionary,
    fit_inversion_recovery,
    fit_monoexp,
    fit_tofts,
    fit_tofts_linear,
    fit_vfa,
    ir_signal,
    m0_finite_tr,
    slice_delays,
    spgr_concentration,
    tofts_concentration,
)


def t_noiseless_maps():
    rng = np.random.default_rng(0)
    te = np.array([5, 10, 15, 20]) * 1e-3
    T2 = rng.uniform(0.01, 0.08, (8, 8))
    S0 = rng.uniform(0.5, 2, (8, 8))
    s0, t2 = fit_monoexp(te, S0[..., None] * np.exp(-te / T2[..., None]))
    assert np.allclose(t2, T2, rtol=1e-6) and np.allclose(s0, S0, rtol=1e-6)
    ti = np.array([0.05, 0.15, 0.4, 0.8, 1.6, 3.0])
    T1 = rng.uniform(0.3, 2.0, (8, 8))
    a, b = 1.0, -1.7  # imperfect inversion
    sig = a + b * np.exp(-ti / T1[..., None])
    t1, _, _ = fit_inversion_recovery(ti, np.abs(sig))
    assert np.allclose(t1, T1, rtol=6e-3), np.max(abs(t1 / T1 - 1))
    t1c, _, _ = fit_inversion_recovery(ti, sig * np.exp(1j * 0.7))
    assert np.allclose(t1c, T1, rtol=6e-3)
    flips = np.array([3, 8, 15, 25])
    tr = 0.015
    m0 = 2.0
    t1v, m0v = fit_vfa(flips, tr, ernst_signal(flips, tr, T1[..., None], m0=m0))
    assert np.allclose(t1v, T1, rtol=1e-6) and np.allclose(m0v, m0)
    return (
        "random 8 x 8 maps without noise: fit_monoexp and fit_vfa exact; fit_inversion_recovery within 0.6 %% on "
        "magnitude data (polarity restored, largest error %.2e) and on complex data"
        % np.max(abs(t1 / T1 - 1))
    )


def t_bssfp_closed_form():
    """bssfp_signal matches the on-resonance closed form of the steady state; 100 Hz off resonance changes it (banding)"""
    on = bssfp_signal(40, 5e-3, 1.0, 0.1, te=0.0)
    e1, e2 = np.exp(-5e-3 / 1.0), np.exp(-5e-3 / 0.1)
    a = np.deg2rad(40)
    ref = np.sin(a) * (1 - e1) / (1 - (e1 - e2) * np.cos(a) - e1 * e2)
    assert abs(abs(on) - ref) < 1e-9, (abs(on), ref)
    assert abs(abs(bssfp_signal(40, 5e-3, 1.0, 0.1, off_resonance_hz=100.0, te=0)) - ref) > 1e-3


def t_dictionary_fit():
    """fit_dictionary on a 400-node inversion-recovery grid: T1 0.9 s within 1 %, scale 3 within 0.05, correlation 1"""
    ti = np.array([0.05, 0.15, 0.4, 0.8, 1.6, 3.0])
    grid = np.geomspace(0.1, 3, 400)
    D = np.array([ir_signal(ti, t, recovery=2.0) for t in grid])
    truth = ir_signal(ti, 0.9, recovery=2.0) * 3.0
    p, sc, co = fit_dictionary(truth[None], D, grid[:, None])
    assert abs(p[0, 0] - 0.9) / 0.9 < 0.01 and abs(sc[0] - 3) < 0.05 and co[0] > 0.9999


def t_epg_closed_forms():
    """EPG with 180 deg refocusing = exp(-n ESP / T2); EPG first echo sin^2(a/2) E2, stimulated echo raises echo 2"""
    e = epg_cpmg(10, 0.01, 0.08, refocus_deg=180.0)
    assert np.allclose(e, np.exp(-np.arange(1, 11) * 0.01 / 0.08), rtol=1e-10)
    e = epg_cpmg(10, 0.01, 0.08, refocus_deg=120.0)
    assert abs(e[0] - np.sin(np.deg2rad(60)) ** 2 * np.exp(-0.01 / 0.08)) < 1e-10 and e[1] > e[0]


def t_epg_dictionary():
    D, P = epg_t2_dictionary(12, 0.01, np.geomspace(0.02, 0.3, 120), np.linspace(0.5, 1.0, 26))
    sig = 2.5 * epg_cpmg(12, 0.01, 0.065, refocus_deg=180 * 0.83, excite_deg=90 * 0.83)
    p, sc, co = fit_dictionary(sig[None], D, P)
    assert abs(p[0, 0] / 0.065 - 1) < 0.03 and abs(p[0, 1] - 0.83) < 0.025
    return "EPG dictionary recovers T2 %.4f and B1 %.2f" % tuple(p[0])


def t_asl_consensus_cbf():
    cbf = asl_cbf_pcasl(0.01, 1.0, pld=1.8, label_duration=1.8)
    ref = 6000 * 0.9 * 0.01 * np.exp(1.8 / 1.65) / (2 * 0.85 * 1.65 * (1 - np.exp(-1.8 / 1.65)))
    assert abs(cbf - ref) < 1e-9
    return "ASL PCASL consensus CBF %.1f ml/100g/min for dM/M0 = 1%%" % cbf


def t_tofts_linear():
    t = np.arange(0, 6, 2 / 60)  # minutes
    cp = 5.0 * (t / 0.3) * np.exp(1 - t / 0.3) + 0.8 * (1 - np.exp(-t / 0.5)) * np.exp(-t / 10)
    ct = tofts_concentration(t, cp, 0.25, 0.3, 0.05)
    k, v, vp = fit_tofts_linear(t, ct[None], cp)
    assert abs(k[0] / 0.25 - 1) < 0.03 and abs(v[0] / 0.3 - 1) < 0.03 and abs(vp[0] - 0.05) < 0.005
    return "extended Tofts linear fit: Ktrans %.3f ve %.3f vp %.3f" % (k[0], v[0], vp[0])


# ---- The tests from here to t_dictionary_noise_floor take their random numbers from one generator, in the order of
# ---- the list at the end of this file.
shared_rng = np.random.default_rng(5)
# DCE frames at non-uniform times (s) and a plasma curve on them
frames = np.sort(np.r_[0.0, shared_rng.uniform(0, 300, 70), 300.0])
frames = np.unique(np.round(frames, 3))
cp_frames = 6.0 * (frames / 30) * np.exp(1 - frames / 30) * (frames > 0) + 0.8 * (
    1 - np.exp(-frames / 120)
)


def ref_conv(t, x, k, up=400):
    """int_0^t[n] x(u) exp(-k (t[n] - u)) du for every frame, by the trapezoid rule on a grid `up` times finer."""
    out = np.zeros_like(t)
    for n in range(1, len(t)):
        u = np.linspace(t[0], t[n], up * n + 1)
        xu = np.interp(u, t, x)
        out[n] = np.trapezoid(xu * np.exp(-k * (t[n] - u)), u)
    return out


def t_conv_exp_pwlinear():
    """conv_exp_pwlinear matches fine-grid quadrature on non-uniform frames (k from 1e-6 to 0.5 /s)"""
    for k in (1e-6, 0.002, 0.05, 0.5):
        assert np.allclose(
            conv_exp_pwlinear(frames, cp_frames, k),
            ref_conv(frames, cp_frames, k),
            rtol=2e-4,
            atol=2e-6,
        )


def t_tofts_from_quadrature():
    """fit_tofts recovers Ktrans, ve and vp within 1% from independently simulated, non-uniformly sampled curves"""
    truth = [(0.25 / 60, 0.30, 0.05), (0.08 / 60, 0.15, 0.02), (0.6 / 60, 0.45, 0.10)]
    ct = np.array(
        [kt * ref_conv(frames, cp_frames, kt / ve) + vp * cp_frames for kt, ve, vp in truth]
    )
    res = fit_tofts(frames, ct, cp_frames)
    for i, (kt, ve, vp) in enumerate(truth):
        assert (
            abs(res["ktrans"][i] / kt - 1) < 0.01
            and abs(res["ve"][i] / ve - 1) < 0.01
            and abs(res["vp"][i] - vp) < 0.002
        ), (res, truth)


def t_spgr_concentration():
    """spgr_concentration inverts the SPGR equation exactly with M0 from the baseline frames"""
    t10 = np.array([1.4, 0.9])
    tr, fa, r1 = 0.004, 15.0, 4.5
    conc = np.array([[0, 0, 0.5, 1.2, 0.8], [0, 0, 0.1, 0.3, 0.2]])
    r1t = 1 / t10[:, None] + r1 * conc
    e1 = np.exp(-tr * r1t)
    a = np.deg2rad(fa)
    sig = 1234.0 * np.sin(a) * (1 - e1) / (1 - np.cos(a) * e1)
    c_est, m0_est = spgr_concentration(sig, t10, tr, fa, r1, n_baseline=2)
    assert np.allclose(c_est, conc, atol=1e-9) and np.allclose(m0_est, 1234.0)


def t_asl_gkm_equals_consensus():
    """asl_gkm_pcasl equals the white-paper single-delay model for PLD >= ATT"""
    tau = 1.8
    dm = asl_gkm_pcasl(2.0, 1.2, tau, cbf=55.0, m0=900.0)
    assert abs(asl_cbf_pcasl(dm, 900.0, pld=2.0, label_duration=tau) - 55.0) < 1e-9


def t_asl_multidelay_effective_delays():
    pld = np.array([0.6, 1.1, 1.6, 2.1, 2.6])
    tau = 1.8
    cbf_t = shared_rng.uniform(20, 90, 400)
    att_t = shared_rng.uniform(0.7, 2.0, 400)
    m0v = shared_rng.uniform(800, 1200, 400)
    slice_off = shared_rng.choice([0.0, 0.1, 0.25, 0.4], 400)
    P = pld[None, :] + slice_off[:, None]
    Y = asl_gkm_pcasl(P, att_t[:, None], tau, cbf_t[:, None], m0v[:, None])
    cbf_e, att_e = fit_asl_multidelay(Y, m0v, P, tau)
    ident = att_t > P[:, 0]  # ATT longer than the shortest effective delay
    assert np.max(np.abs(cbf_e / cbf_t - 1)) < 0.01 and np.max(np.abs(att_e - att_t)[ident]) < 0.006
    assert np.all(att_e[~ident] >= att_t[~ident] - 1e-9) and np.all(
        att_e[~ident] <= P[~ident, 0] + 0.006
    )
    # the frequent error: treating PLD as the time since the START of labelling (drops tau) shifts ATT and CBF
    Yw = asl_gkm_pcasl(P - tau, att_t[:, None] - tau, tau, cbf_t[:, None], m0v[:, None])
    assert np.allclose(Yw * np.exp(-tau / 1.65), Y)
    return (
        "fit_asl_multidelay recovers CBF and ATT with per-voxel effective delays (PLD + slice timing);"
        " ATT below the shortest delay is reported as its upper bound, CBF stays exact;"
        f" a model that uses PLD as time since label start matches these curves only with ATT shifted by -{tau} s and CBF scaled by exp(-tau/T1b)"
    )


def t_asl_pairs_and_m0():
    """asl_pairs_by_delay is order independent; m0_finite_tr applies the saturation-recovery correction"""
    vols = np.zeros((2, 8))
    ty = ["control", "label"] * 4
    dl = [0.5, 0.5, 1.0, 1.0, 0.5, 0.5, 1.0, 1.0]
    vols[:, [0, 4]] = 10
    vols[:, [1, 5]] = 9
    vols[:, [2, 6]] = 10
    vols[:, [3, 7]] = 9.5
    perm = shared_rng.permutation(8)
    u1, d1 = asl_pairs_by_delay(vols, ty, dl)
    u2, d2 = asl_pairs_by_delay(vols[:, perm], np.array(ty)[perm], np.array(dl)[perm])
    assert np.allclose(u1, [0.5, 1.0]) and np.allclose(d1, [[1.0, 0.5]] * 2) and np.allclose(d2, d1)
    assert abs(m0_finite_tr(1.0, 2.5, 1.3) - 1 / (1 - np.exp(-2.5 / 1.3))) < 1e-12


def t_dictionary_noise_floor():
    """Rician-aware dictionary matching at low SNR (EPG T2 with imperfect refocusing)."""
    esp, ne = 0.01, 16
    D, Pp = epg_t2_dictionary(ne, esp, np.geomspace(0.02, 0.3, 120), np.linspace(0.45, 1.0, 56))
    t2_true, b1_true, sigma = 0.07, 0.55, 0.04
    clean = epg_cpmg(ne, esp, t2_true, refocus_deg=180 * b1_true, excite_deg=90 * b1_true)
    noisy = np.abs(
        clean[None]
        + sigma * (shared_rng.normal(size=(400, ne)) + 1j * shared_rng.normal(size=(400, ne)))
    )
    p_plain, _, _ = fit_dictionary(noisy, D, Pp)
    p_rice, _, _ = fit_dictionary(noisy, D, Pp, noise_sigma=sigma)
    b_plain = np.median(p_plain[:, 0]) / t2_true - 1
    b_rice = np.median(p_rice[:, 0]) / t2_true - 1
    assert abs(b_rice) < abs(b_plain) and abs(b_rice) < 0.05, (b_plain, b_rice)
    return f"fit_dictionary(noise_sigma=...) removes most of the noise-floor T2 bias at low SNR: {b_plain:+.1%} -> {b_rice:+.1%}"


def t_monoexp_rss_noise_floor():
    """Root-sum-of-squares magnitude at low SNR biases mono-exponential T2 upward; the noise-floor model removes it."""
    rng = np.random.default_rng(7)
    te = np.arange(1, 9) * 0.010  # seconds, as everywhere in the module
    t2v = 0.070
    nv = 4000
    n_ch = 12
    wc = rng.uniform(0.2, 1.0, (n_ch, 1))
    wc /= np.sqrt((wc**2).sum())
    sigma = 0.045
    sclean = np.exp(-te / t2v)[None, :] * np.ones((nv, 1))
    coils = wc[None] * sclean[:, None, :] + sigma * (
        rng.normal(size=(nv, n_ch, 8)) + 1j * rng.normal(size=(nv, n_ch, 8))
    )
    magn = np.sqrt((np.abs(coils) ** 2).sum(1))
    _, t2_plain = fit_monoexp(te, magn)
    _, t2_aware = fit_monoexp(te, magn, noise_sigma=sigma, n_channels=n_ch)
    bp, ba = np.median(t2_plain) / t2v - 1, np.median(t2_aware) / t2v - 1
    assert bp > 0.04 and abs(ba) < 0.02, (bp, ba)
    _, t2_hi = fit_monoexp(te, np.exp(-te / t2v)[None, :] * np.ones((5, 1)), noise_sigma=1e-6)
    assert np.allclose(t2_hi, t2v, rtol=1e-6)
    return f"fit_monoexp(noise_sigma=, n_channels=): RSS of {n_ch} channels at last-echo SNR {np.exp(-te[-1] / t2v) / sigma:.1f}: median T2 bias {bp:+.1%} -> {ba:+.1%}"


def t_epg_dictionary_t1():
    """With refocusing below 180 deg, stimulated echoes carry T1: build the EPG dictionary with the sample's own T1."""
    sig = epg_cpmg(28, 0.007, 0.14, t1=0.5, refocus_deg=115 * 0.88, excite_deg=90 * 0.88)

    def t2_error(t1):
        D, P = epg_t2_dictionary(
            28,
            0.007,
            np.geomspace(0.05, 0.4, 90),
            np.linspace(0.75, 1.05, 31),
            t1=t1,
            refocus_deg=115,
        )
        return fit_dictionary(np.abs(sig)[None], D, P)[0][0, 0] / 0.14 - 1

    ew, er = t2_error(1.0), t2_error(0.5)
    assert abs(ew) > 0.03 and abs(er) < 0.015, (ew, er)
    return f"EPG dictionary T1: default T1 gives a T2 error of {ew:+.1%} at 115 deg refocusing; the sample's T1 gives {er:+.1%}"


def t_asl_efficiency_and_slice_delays():
    """Background-suppression efficiency and per-slice delays for 2D multislice pCASL."""
    assert (
        abs(asl_effective_efficiency(0.83, 2, 0.94) - 0.83 * 0.94**2) < 1e-12
        and asl_effective_efficiency(0.83) == 0.83
    )
    d = slice_delays(1.7, [1, 3, 5, 0, 2, 4], 0.035)
    assert np.allclose(d, [1.805, 1.7, 1.84, 1.735, 1.875, 1.77]), d
    cbf_true = 55.0
    m0v = 1200.0
    t1b = 1.65
    tau = 1.6
    aeff = asl_effective_efficiency(0.83, 3, 0.94)
    dm = (
        cbf_true * 2 * aeff * t1b * m0v * (1 - np.exp(-tau / t1b)) * np.exp(-d / t1b) / (6000 * 0.9)
    )
    cbf = asl_cbf_pcasl(dm, m0v, d, tau, efficiency=aeff)
    naive = asl_cbf_pcasl(dm, m0v, 1.7, tau, efficiency=0.83)
    assert (
        np.allclose(cbf, cbf_true)
        and naive.max() / cbf_true - 1 < -0.05
        and naive.min() / cbf_true - 1 < -0.15
    )
    return (
        "asl_effective_efficiency and slice_delays: exact CBF; without them the error is %.0f%% to %.0f%%"
        % (100 * (naive.max() / cbf_true - 1), 100 * (naive.min() / cbf_true - 1))
    )


# ---- Truth comes from closed forms or from the forward models below, which share no code with the helper under test.
def _warned(fn, word):
    """(result, True if a UserWarning with word was issued)."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = fn()
    return out, any(
        word.lower() in str(x.message).lower() and issubclass(x.category, UserWarning) for x in w
    )


def _buxton_numeric(pld, att, tau, cbf, m0, t1b=1.65, alpha=0.85, lam=0.9, dt=5e-4):
    """pCASL dM at the time tau + pld after the START of labelling: 2 alpha (M0 / lambda) f times the convolution of the
    delivery (exp(-att / T1b) while att < u < att + tau) with exp(-(t - u) / T1b), by the midpoint rule."""
    t = tau + pld
    u = np.arange(0, t, dt) + dt / 2
    c = np.where((u > att) & (u < att + tau), np.exp(-att / t1b), 0.0)
    return 2 * alpha * (m0 / lam) * (cbf / 6000.0) * np.sum(c * np.exp(-(t - u) / t1b)) * dt


def _cpmg_isochromats(n_echoes, esp, t2, t1, refocus_deg, excite_deg, n_iso=256):
    """CPMG echo magnitudes from n_iso isochromats spread over one cycle of dephasing per half echo spacing (hard pulses)."""
    phi = 2 * np.pi * np.arange(n_iso) / n_iso
    M = np.zeros((n_iso, 3))
    M[:, 2] = 1.0

    def rot_x(a):
        c, s = np.cos(a), np.sin(a)
        return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])

    def rot_y(a):
        c, s = np.cos(a), np.sin(a)
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])

    def free(M, t):
        e1, e2 = np.exp(-t / t1), np.exp(-t / t2)
        c, s = np.cos(phi), np.sin(phi)
        return np.stack(
            [
                e2 * (c * M[:, 0] - s * M[:, 1]),
                e2 * (s * M[:, 0] + c * M[:, 1]),
                1 + (M[:, 2] - 1) * e1,
            ],
            1,
        )

    M = M @ rot_y(np.deg2rad(excite_deg)).T
    R = rot_x(np.deg2rad(refocus_deg))
    out = []
    for _ in range(n_echoes):
        M = free(free(M, esp / 2) @ R.T, esp / 2)
        out.append(abs(np.mean(M[:, 0] + 1j * M[:, 1])))
    return np.array(out)


def _gamma_aif(ts, t0=20.0):
    """Plasma concentration (mM): first pass peaking 8 s after the arrival at t0, then a slow tail."""
    u = np.clip(np.asarray(ts, float) - t0, 0, None)
    first_pass = 6.0 * (u / 8.0) * np.exp(1 - u / 8.0)
    return first_pass + 1.0 * (1 - np.exp(-u / 15.0)) * np.exp(-u / 600.0)


def _tissue_quadrature(ts, ktrans_per_min, ve, vp, delay=0.0, dt=0.02):
    """Extended Tofts Ct(t) = vp Cp(t - delay) + Ktrans int_0^t Cp(u - delay) exp(-kep (t - u)) du, midpoint rule."""
    kt = ktrans_per_min / 60.0
    kep = kt / ve
    out = []
    for t in np.asarray(ts, float):
        u = np.arange(0, t, dt) + dt / 2
        out.append(
            vp * _gamma_aif(t - delay)
            + kt * np.sum(_gamma_aif(u - delay) * np.exp(-kep * (t - u))) * dt
        )
    return np.array(out)


def t_ir_complex_phase():
    """Complex IR data whose longest TI is near the null: T1 as good as with the true phase, a >= 0."""
    rng = np.random.default_rng(31)
    worst = 0.0
    gap = 0.0
    sign = 1.0
    for ti, t1 in (
        (np.array([0.1, 0.4, 0.8, 1.3, 2.0]), 3.0),
        (np.array([0.05, 0.15, 0.3, 0.5, 0.75, 1.0]), 1.5),
        (np.array([0.05, 0.2, 0.5, 1.0, 2.0, 4.0]), 1.0),
    ):
        for snr in (25, 50, 100):
            s = 1.0 - 2.0 * np.exp(-ti / t1)  # last sample -0.03, -0.03 and +0.96 of M0
            noise = (rng.normal(size=(2000, len(ti))) + 1j * rng.normal(size=(2000, len(ti)))) / snr
            data = (s[None] + noise) * np.exp(1j * rng.uniform(0, 2 * np.pi, (2000, 1)))
            T1, a, b = fit_inversion_recovery(ti, data)
            # the fit of the data with the true phase removed
            oracle = fit_inversion_recovery(ti, (s[None] + noise).real, magnitude=False)[0]
            err = np.median(T1) / t1 - 1
            worst = max(worst, abs(err))
            gap = max(gap, abs(np.median(T1) - np.median(oracle)) / t1)
            sign = min(sign, np.mean((a >= 0) & (b < 0)))
    assert worst < 0.03 and gap < 0.01, (
        f"median T1 error up to {worst:.1%}, up to {gap:.1%} from the true-phase fit"
    )
    assert sign > 0.95, f"a >= 0 and b < 0 in only {sign:.0%} of voxels"
    return f"median T1 error at most {worst:.1%} in 9 cells (TI sets x SNR 25 to 100), within {gap:.1%} of the true-phase fit"


def t_ir_guards():
    """TI axis first and too few TIs raise; TI in ms against the default grid and a T1 beyond the grid warn."""
    ti = np.array([0.05, 0.2, 0.5, 0.9, 1.5, 2.4])
    sig = np.abs(1 - 2 * np.exp(-ti / 1.2))
    assert raises(
        lambda: fit_inversion_recovery(ti, np.tile(sig[:, None, None], (1, 5, 8))),
        "LAST axis",
        "n_ti",
    ), "images [n_ti, 5, 8] are accepted"
    assert raises(lambda: fit_inversion_recovery(ti[:3], sig[None, :3]), "at least 4")
    out, w = _warned(
        lambda: fit_inversion_recovery(ti * 1e3, sig[None]), "for ti in ms pass t1_range in ms"
    )
    assert w and np.isnan(out[0][0]), (
        "ti in ms against the default t1_range (s) gives no warning that names the unit"
    )
    t1_ms = fit_inversion_recovery(ti * 1e3, sig[None], t1_range=(20, 6000))[0]
    assert abs(t1_ms[0] / 1200 - 1) < 0.006
    t1c = fit_inversion_recovery(ti[:3], (1 - 2 * np.exp(-ti[:3] / 0.4))[None] * np.exp(0.5j))[0]
    assert abs(t1c[0] / 0.4 - 1) < 0.006
    out, w = _warned(
        lambda: fit_inversion_recovery(ti, np.abs(1 - 2 * np.exp(-ti / 9.0))[None]),
        "end of t1_range",
    )
    assert w and out[0][0] == 6.0
    return "axis and count errors raise and name what is expected; ti in ms against the default grid warns; 3 complex TIs still fit; T1 9 s against a grid to 6 s warns"


def t_ir_signal_tr():
    """ir_signal(tr=) is the steady state of inversion, 90-degree readout at TI and recovery for TR - TI."""
    ti = np.array([0.05, 0.2, 0.5, 0.9, 1.5, 2.4])
    tr, t1 = 3.0, 1.2
    mz = 1.0
    for _ in range(40):  # Bloch loop over repetitions
        loop = 1 - (1 + mz) * np.exp(-ti / t1)
        mz = 1 - np.exp(-(tr - ti) / t1)
    assert np.allclose(ir_signal(ti, t1, tr=tr), loop, atol=1e-12) and np.allclose(
        loop, 1 - 2 * np.exp(-ti / t1) + np.exp(-tr / t1)
    )
    assert np.array_equal(ir_signal(ti, t1, recovery=tr - ti), ir_signal(ti, t1, tr=tr))
    assert raises(lambda: ir_signal(ti, t1, recovery=2.0, tr=tr), "not both") and raises(
        lambda: ir_signal(ti, t1, tr=1.0), "tr"
    )
    return (
        "equals the Bloch loop and 1 - 2 exp(-TI/T1) + exp(-TR/T1); recovery=TR differs by %.2f"
        % np.abs(ir_signal(ti, t1, recovery=tr) - loop).max()
    )


def t_monoexp_power_floor():
    """With the true sigma, floor='power' removes the noise-floor bias that floor='root' over-corrects."""
    rng = np.random.default_rng(41)
    te = np.arange(1, 9) * 0.005
    t2 = 0.03
    out = []
    for n_ch in (1, 8):
        s0 = 3.0 / np.exp(-te[-1] / t2)  # last-echo SNR 3, sigma 1 per real component
        coils = (
            (s0 * np.exp(-te / t2))[None, None, :] / np.sqrt(n_ch)
            + rng.normal(size=(20000, n_ch, 8))
            + 1j * rng.normal(size=(20000, n_ch, 8))
        )
        mag = np.sqrt((np.abs(coils) ** 2).sum(1))
        plain = np.median(fit_monoexp(te, mag)[1]) / t2 - 1
        root = np.median(fit_monoexp(te, mag, noise_sigma=1.0, n_channels=n_ch)[1]) / t2 - 1
        power = (
            np.median(fit_monoexp(te, mag, noise_sigma=1.0, n_channels=n_ch, floor="power")[1]) / t2
            - 1
        )
        assert plain > 0.02 and root < -0.015 and abs(power) < 0.01, (n_ch, plain, root, power)
        out.append(f"{n_ch} channel(s): none {plain:+.1%}, root {root:+.1%}, power {power:+.1%}")
    clean = 2.0 * np.exp(-te / t2)[None] * np.ones((3, 1))
    for s in (0.0, 1e-6):  # no noise: the power fit is exact
        assert np.allclose(fit_monoexp(te, clean, noise_sigma=s, floor="power")[1], t2, rtol=1e-9)
    assert raises(lambda: fit_monoexp(te, clean, noise_sigma=1.0, floor="mean"), "floor")
    return "median T2 error at last-echo SNR 3: " + "; ".join(out)


def t_monoexp_background_nan():
    """All-zero voxels return NaN, not T2 = 1e6; a wrong echo axis is named."""
    te = np.array([2.0, 7.0, 12.0, 17.0]) * 1e-3
    img = np.zeros((3, 4))
    img[1] = 5.0 * np.exp(-te / 0.02)
    s0, t2 = fit_monoexp(te, img)
    assert (
        np.isnan(t2[[0, 2]]).all() and np.isnan(s0[[0, 2]]).all() and abs(t2[1] / 0.02 - 1) < 1e-6
    ), f"zero voxels return T2 = {t2[[0, 2]]}"
    assert raises(lambda: fit_monoexp(te, np.ones((4, 6, 5))), "LAST axis", "n_echo")
    return "zero voxels are NaN, their neighbour keeps T2 0.0200"


def t_dictionary_rss_channels():
    """Root-sum-of-squares data need n_channels; with it the dictionary T2 is unbiased."""
    rng = np.random.default_rng(51)
    te = np.arange(1, 9) * 0.01
    n_ch = 8
    grid = np.geomspace(0.02, 0.3, 300)
    D = np.exp(-te[None] / grid[:, None])
    wc = rng.uniform(0.3, 1.0, (n_ch, 1))
    wc /= np.sqrt((wc**2).sum())
    sigma = 0.05
    mag = np.sqrt(
        (
            np.abs(
                wc[None] * np.exp(-te / 0.06)[None, None, :]
                + sigma * (rng.normal(size=(4000, n_ch, 8)) + 1j * rng.normal(size=(4000, n_ch, 8)))
            )
            ** 2
        ).sum(1)
    )
    e = [
        np.median(p[0][:, 0]) / 0.06 - 1
        for p in (
            fit_dictionary(mag, D, grid),
            fit_dictionary(mag, D, grid, noise_sigma=sigma),
            fit_dictionary(mag, D, grid, noise_sigma=sigma, n_channels=n_ch),
        )
    ]
    assert e[0] > 0.10 and e[1] > 0.08 and abs(e[2]) < 0.02, e
    return f"8-channel RSS, median T2 error: no sigma {e[0]:+.1%}, sigma with n_channels=1 {e[1]:+.1%}, n_channels=8 {e[2]:+.1%}"


def t_dictionary_interpolate():
    """interpolate=True returns values between nodes (one parameter, and T2 x B1 against an isochromat simulation)."""
    te = np.arange(1, 9) * 0.01
    g = np.geomspace(0.02, 0.3, 80)
    D = np.exp(-te[None] / g[:, None])
    mid = np.sqrt(g[:-1] * g[1:])
    Y = 5.0 * np.exp(-te[None] / mid[:, None])
    near = np.abs(fit_dictionary(Y, D, g)[0][:, 0] / mid - 1).max()
    fine = np.abs(fit_dictionary(Y, D, g, interpolate=True)[0][:, 0] / mid - 1).max()
    assert near > 0.015 and fine < 0.003, (near, fine)
    for k in (0, 5):  # the noise-floor path interpolates too
        assert (
            abs(
                fit_dictionary(Y[k : k + 1], D, g, noise_sigma=1e-9, interpolate=True)[0][0, 0]
                / mid[k]
                - 1
            )
            < 0.003
        )
    # a truth on a node
    assert (
        np.abs(
            fit_dictionary(5.0 * D[[0, 7, 79]], D, g, interpolate=True)[0][:, 0] / g[[0, 7, 79]] - 1
        ).max()
        < 0.002
    )
    # truth beyond the grid: the edge
    assert (
        abs(fit_dictionary(np.exp(-te / 0.9)[None], D, g, interpolate=True)[0][0, 0] - 0.3) < 1e-12
    )
    t2g = np.geomspace(0.036, 0.2, 40)
    b1g = np.linspace(0.5, 1.0, 21)
    Dd, Pp = epg_t2_dictionary(12, 0.016, t2g, b1g, t1=0.55)
    cases = [(0.047, 0.71), (0.083, 0.887), (0.131, 0.93)]
    sig = np.array(
        [3.0 * _cpmg_isochromats(12, 0.016, t2, 0.55, 180 * b1, 90 * b1) for t2, b1 in cases]
    )
    pn = fit_dictionary(sig, Dd, Pp)[0]
    perm = np.random.default_rng(0).permutation(len(Dd))
    pi = fit_dictionary(sig, Dd[perm], Pp[perm], interpolate=True)[0]
    en = np.abs(pn[:, 0] / [c[0] for c in cases] - 1).max()
    ei = np.abs(pi[:, 0] / [c[0] for c in cases] - 1).max()
    assert en > 0.01 and ei < 0.003 and np.abs(pi[:, 1] - [c[1] for c in cases]).max() < 0.004, (
        en,
        ei,
        pi,
    )
    assert raises(lambda: fit_dictionary(sig, Dd[:-1], Pp[:-1], interpolate=True), "product grid")
    return f"largest T2 error: 80-node grid {near:.2%} -> {fine:.3%}; EPG T2 x B1 grid {en:.2%} -> {ei:.3%}"


def t_dictionary_chunk():
    """chunk= bounds memory and returns the result of the single block."""
    rng = np.random.default_rng(61)
    te = np.arange(1, 13) * 0.01
    g = np.geomspace(0.02, 0.4, 3000)
    D = np.exp(-te[None] / g[:, None])
    Y = np.exp(-te[None] / rng.uniform(0.03, 0.3, (2000, 1))) + 0.01 * rng.normal(size=(2000, 12))

    def traced(**kw):
        """(result of fit_dictionary, peak of the traced memory in bytes)."""
        tracemalloc.start()
        result = fit_dictionary(Y, D, g, noise_sigma=0.01, interpolate=True, **kw)
        peak = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        return result, peak

    whole, peak_whole = traced()
    chunked, peak_chunked = traced(chunk=100)
    assert all(np.allclose(a, b, rtol=1e-9, atol=0) for a, b in zip(chunked, whole))
    assert peak_chunked < 0.25 * peak_whole, (peak_whole, peak_chunked)
    assert raises(
        lambda: fit_dictionary(np.moveaxis(Y.reshape(40, 50, 12), -1, 0), D, g),
        "LAST axis",
        "n_contrast",
    )
    return f"2000 voxels x 3000 entries: peak memory {peak_whole / 1e6:.0f} MB in one block, {peak_chunked / 1e6:.0f} MB with chunk=100, same result"


def t_dictionary_empty_voxels():
    """A voxel of zeros or with a non-finite sample has nothing to match: NaN parameters, not the first dictionary entry."""
    te = np.arange(1, 9) * 0.01
    g = np.geomspace(0.02, 0.3, 80)
    D = np.exp(-te[None] / g[:, None])
    Y = np.zeros((3, 8))
    Y[1] = 2.0 * np.exp(-te / g[40])
    Y[2] = Y[1]
    Y[2, 3] = np.nan
    for kw in (
        {},
        {"noise_sigma": 0.01},
        {"interpolate": True},
        {"noise_sigma": 0.01, "interpolate": True, "chunk": 2},
    ):
        par = fit_dictionary(Y, D, g, **kw)[0][:, 0]
        assert np.isnan(par[[0, 2]]).all() and abs(par[1] / g[40] - 1) < 0.002, (
            f"voxel of zeros and voxel with a NaN sample return T2 = {par[[0, 2]]}"
        )
    return "voxels of zeros or with a NaN sample return NaN parameters; their neighbour keeps its value"


def t_epg_vectorised():
    """epg_cpmg takes arrays of T2, T1 and angles; it matches an isochromat simulation; mixed units warn."""
    t2 = np.array([0.045, 0.08, 0.12])
    b1 = np.array([[0.52], [0.68], [1.4]])
    vec = epg_cpmg(14, 0.006, t2, 0.55, 80 * b1, 90 * b1)
    assert vec.shape == (3, 3, 14)
    one = np.array([[epg_cpmg(14, 0.006, t, 0.55, 80 * b, 90 * b) for t in t2] for b in b1[:, 0]])
    assert np.abs(vec - one).max() < 1e-12
    iso = np.array(
        [[_cpmg_isochromats(14, 0.006, t, 0.55, 80 * b, 90 * b) for t in t2] for b in b1[:, 0]]
    )
    d = np.abs(vec - iso).max()
    assert d < 1e-9, d
    D, P = epg_t2_dictionary(14, 0.006, t2, b1[:, 0], t1=0.55, refocus_deg=80)
    assert (
        np.array_equal(P, [(t, b) for t in t2 for b in b1[:, 0]])
        and np.abs(D.reshape(3, 3, 14) - np.swapaxes(vec, 0, 1)).max() < 1e-12
    )
    # ms with the default t1 = 1.0 (s): a warning, the value is kept
    out, w = _warned(lambda: epg_cpmg(8, 10.0, 80.0), "not in one unit")
    assert (
        w
        and np.allclose(out, np.exp(-np.arange(1, 9) * 10.0 / 80.0), rtol=1e-12)
        and _warned(
            lambda: epg_t2_dictionary(8, 10.0, np.geomspace(20, 300, 5), [0.8, 1.0]),
            "not in one unit",
        )[1]
    )
    # consistent ms: no warning
    assert not _warned(lambda: epg_cpmg(8, 10.0, 80.0, t1=1000.0), "not in one unit")[1]
    assert np.allclose(
        epg_cpmg(8, 10.0, 80.0, t1=1100.0), epg_cpmg(8, 0.010, 0.080, t1=1.1), rtol=1e-12
    )
    return f"array call = scalar calls; largest difference to the isochromat simulation {d:.1e}; esp and T2 in ms with t1 = 1.0 warn"


def t_asl_noise_voxels():
    """Pure noise is not fitted with CBF in the thousands; clean curves keep CBF and ATT, also with an arrival later
    than the longest delay (warning); a voxel with signal at one delay only is NaN."""
    rng = np.random.default_rng(143)
    pld = np.array([0.25, 0.75, 1.25, 1.75, 2.25, 2.75])
    tau = 1.8
    m0 = 1000.0
    ref = _buxton_numeric(pld[-1], 1.0, tau, 60.0, m0)  # dM of a CBF-60 voxel at the last delay
    # noise SD = 2.0 x the SD of a CBF-60 curve; five seeds gave 2.2 to 2.8 % above 300 and a largest CBF of 870 to 1200
    cbf, att = fit_asl_multidelay(ref * rng.normal(size=(4000, 6)), m0, pld, tau)
    high = np.mean(cbf > 300)
    top = np.nanmax(cbf)
    assert high < 0.06 and top < 5000, (
        f"{high:.1%} of pure-noise voxels above 300 ml/100 g/min, largest {top:.0f}"
    )
    assert np.isnan(att[cbf == 0]).all()
    for a_true, c_true in ((0.6, 35.0), (1.4, 60.0), (2.3, 80.0)):
        Y = np.array([[_buxton_numeric(p, a_true, tau, c_true, m0) for p in pld]])
        c, a = fit_asl_multidelay(Y, m0, pld, tau)
        assert abs(c[0] / c_true - 1) < 0.005 and abs(a[0] - a_true) < 0.006, (c, a)
    late = np.array([[_buxton_numeric(p, 3.3, tau, 60.0, m0) for p in pld]])
    (c, a), w = _warned(
        lambda: fit_asl_multidelay(late, m0, pld, tau),
        "arrival later than the longest delay in 1 of 1 voxels",
    )
    # returned as fitted, with a warning
    assert w and abs(c[0] / 60 - 1) < 0.005 and abs(a[0] - 3.3) < 0.006, (c, a, w)
    # signal at the last delay only
    one = np.array([[_buxton_numeric(p, 4.2, tau, 60.0, m0) for p in pld]])
    (c1, a1), w1 = _warned(
        lambda: fit_asl_multidelay(one, m0, pld, tau), "signal at one delay only"
    )
    assert w1 and np.isnan(c1[0]) and np.isnan(a1[0]) and np.count_nonzero(one) == 1, (c1, a1, w1)
    c, a = fit_asl_multidelay(late, m0, pld, tau, att_grid=np.arange(0, 4.0, 0.005))
    assert abs(c[0] / 60 - 1) < 0.005 and abs(a[0] - 3.3) < 0.006
    bad = np.tile(late, (2, 1))
    bad[0, 2] = np.nan
    assert np.isnan(fit_asl_multidelay(bad, m0, pld, tau, att_grid=np.arange(0, 4.0, 0.005))[0][0])
    return (
        f"noise of 2 x the SD of a CBF-60 curve: {high:.2%} of voxels above 300 ml/100 g/min (largest {top:.0f}), {np.mean(np.isnan(cbf)):.0%} NaN; "
        "ATT 3.3 s after the longest delay 2.75 s returns CBF 60 with a warning; signal at one delay only is NaN"
    )


def t_asl_units_rejected():
    """Milliseconds and percent raise in the ASL models (CBF depends on the absolute unit); m0_finite_tr, which uses
    only tr / t1_tissue, warns for two units and keeps its value; values in seconds are unchanged."""
    y3 = np.ones((1, 3))
    n_ms = 0
    for fn in (
        lambda: asl_cbf_pcasl(10.0, 1000.0, 1.8, 1800.0),
        lambda: asl_cbf_pcasl(10.0, 1000.0, 1800.0, 1.8),
        lambda: asl_cbf_pcasl(10.0, 1000.0, 1.8, 1.8, t1_blood=1650.0),
        lambda: asl_cbf_pasl(10.0, 1000.0, 1800.0, 0.7),
        lambda: asl_cbf_pasl(10.0, 1000.0, 1.8, 700.0),
        lambda: asl_gkm_pcasl(1800.0, 1.2, 1.8),
        lambda: asl_gkm_pcasl(1.8, 1.2, 1800.0),
        lambda: fit_asl_multidelay(y3, 1000.0, np.array([500.0, 1500.0, 2500.0]), 1800.0),
        lambda: fit_asl_multidelay(y3, 1000.0, np.array([0.5, 1.5, 2.5]), 1.8, t1_blood=1650.0),
    ):
        n_ms += 1
        assert raises(fn, "seconds"), (
            f"call {n_ms} with a time in ms does not raise a ValueError naming seconds"
        )
    for fn in (
        lambda: asl_effective_efficiency(0.85, 2, 93),
        lambda: asl_effective_efficiency(85, 2, 0.93),
        lambda: asl_cbf_pcasl(10.0, 1000.0, 1.8, 1.8, efficiency=85),
        lambda: fit_asl_multidelay(y3, 1000.0, np.array([0.5, 1.5, 2.5]), 1.8, efficiency=85),
    ):
        assert raises(fn, "fraction"), "an efficiency in percent is accepted"
    # negative delays stay legal
    assert (
        m0_finite_tr(1.0, 4.0) == 1 / (1 - np.exp(-4.0 / 1.3))
        and asl_gkm_pcasl(-0.5, -1.0, 1.8) > 0
    )
    (a, wa), (b, wb), (c, wc) = (
        _warned(lambda: m0_finite_tr(1.0, *x), "one unit")
        for x in ((4000.0,), (4.0, 1300.0), (4000.0, 1300.0))
    )
    assert wa and a == 1.0 and wb and b == 1 / (1 - np.exp(-4.0 / 1300.0)), (
        "tr in ms with t1_tissue in s (or the reverse) gives no warning"
    )
    assert not wc and c == m0_finite_tr(1.0, 4.0, 1.3)  # both in ms: same value, no warning
    return f"{n_ms} calls with a time in ms and 4 with a percentage raise ValueError naming seconds or a fraction; m0_finite_tr with two units warns"


def t_asl_reversed_and_grouping():
    """label - control warns instead of returning an empty map in silence; a delay without its pair raises."""
    pld = np.array([0.5, 1.0, 1.5, 2.0, 2.5])
    Y = np.array([[_buxton_numeric(p, a, 1.8, 60.0, 1000.0) for p in pld] for a in (0.8, 1.2, 1.6)])
    (c, a), w = _warned(lambda: fit_asl_multidelay(-Y, 1000.0, pld, 1.8), "control - label")
    assert w and np.all(c == 0) and np.isnan(a).all(), (
        f"label - control: warning {w}, CBF {c}, ATT {a}"
    )
    assert _warned(lambda: asl_cbf_pcasl(-Y[:, -1], 1000.0, 2.5, 1.8), "control - label")[1]
    assert not _warned(lambda: fit_asl_multidelay(Y, 1000.0, pld, 1.8), "control - label")[1]
    vols = np.ones((2, 6))
    dl = [0.5, 0.5, 1.0, 1.0, 1.5, 1.5]
    assert raises(lambda: asl_pairs_by_delay(vols, ["control", "tag"] * 3, dl), "'label'", "tag")
    assert raises(
        lambda: asl_pairs_by_delay(vols, ["control", "label"] * 2 + ["control", "control"], dl),
        "1.5",
    )
    assert raises(
        lambda: asl_pairs_by_delay(np.ones((6, 2, 2)), ["control", "label"] * 3, dl),
        "LAST axis",
        "n_volume",
    )
    u, d = asl_pairs_by_delay(
        vols,
        ["m0scan", "label", "control", "label", "control", "label"],
        [0, 0.5, 0.5, 0.5, 1.0, 1.0],
    )
    assert np.allclose(u, [0.5, 1.0])
    return 'reversed subtraction warns "expected control - label"; missing words are listed'


def t_asl_partition_applied_once():
    """ASL card: the helpers apply lambda (partition) themselves, exactly once, to the tissue M0: closed forms of the
    consensus formulas and of the kinetic model with a lambda that is not the default; doubling lambda doubles CBF."""
    dm, m0, pld, tau, t1b, eff, lam = 5.0, 1000.0, 1.5, 1.2, 2.9, 0.45, 0.8
    kw = dict(t1_blood=t1b, efficiency=eff)
    # pCASL, lambda once
    ref = 6000 * lam * dm * np.exp(pld / t1b) / (2 * eff * t1b * m0 * (1 - np.exp(-tau / t1b)))
    c = asl_cbf_pcasl(dm, m0, pld, tau, partition=lam, **kw)
    assert (
        abs(c / ref - 1) < 1e-12
        and abs(asl_cbf_pcasl(dm, m0, pld, tau, partition=2 * lam, **kw) / c - 2) < 1e-12
    )
    # default lambda 0.9
    assert abs(asl_cbf_pcasl(dm, m0, pld, tau, **kw) / (ref * 0.9 / lam) - 1) < 1e-12
    ti, ti1 = 2.0, 0.8
    refp = 6000 * lam * dm * np.exp(ti / t1b) / (2 * eff * ti1 * m0)  # QUIPSS II, lambda once
    p = asl_cbf_pasl(dm, m0, ti, ti1, partition=lam, **kw)
    assert (
        abs(p / refp - 1) < 1e-12
        and abs(asl_cbf_pasl(dm, m0, ti, ti1, partition=2 * lam, **kw) / p - 2) < 1e-12
    )
    # defaults 0.9, 0.98
    assert (
        abs(asl_cbf_pasl(dm, m0, ti, ti1, t1_blood=t1b) / (refp * (0.9 / lam) * (eff / 0.98)) - 1)
        < 1e-12
    )
    cbf, att = 90.0, 1.0
    f = cbf / 6000.0  # kinetic model: dM = 2 alpha (M0 / lambda) f ...
    # pld >= att
    after = 2 * eff * (m0 / lam) * f * t1b * np.exp(-pld / t1b) * (1 - np.exp(-tau / t1b))
    # pld 0.5 < att
    during = (
        2 * eff * (m0 / lam) * f * t1b * np.exp(-att / t1b) * (1 - np.exp(-(tau + 0.5 - att) / t1b))
    )
    g = asl_gkm_pcasl(np.array([pld, 0.5]), att, tau, cbf=cbf, m0=m0, partition=lam, **kw)
    assert np.allclose(g, [after, during], rtol=1e-12) and np.allclose(
        asl_gkm_pcasl(np.array([pld, 0.5]), att, tau, cbf=cbf, m0=m0, partition=2 * lam, **kw),
        g / 2,
        rtol=1e-12,
    )
    # numerical integral of the delivery
    assert (
        abs(g[0] / _buxton_numeric(pld, att, tau, cbf, m0, t1b=t1b, alpha=eff, lam=lam) - 1) < 2e-3
    )
    plds = np.array([0.5, 1.0, 1.5, 2.0, 2.5])
    Y = np.array(
        [[_buxton_numeric(q, 1.2, tau, cbf, m0, t1b=t1b, alpha=eff, lam=lam) for q in plds]]
    )
    c1, a1 = fit_asl_multidelay(Y, m0, plds, tau, partition=lam, **kw)
    c2, _ = fit_asl_multidelay(Y, m0, plds, tau, partition=2 * lam, **kw)
    c9, _ = fit_asl_multidelay(Y, m0, plds, tau, **kw)
    twice, _ = fit_asl_multidelay(Y, m0 / lam, plds, tau, partition=lam, **kw)
    assert (
        abs(c1[0] / cbf - 1) < 0.005
        and abs(a1[0] - 1.2) < 0.006
        and abs(c2[0] / c1[0] - 2) < 1e-9
        and abs(c9[0] / c1[0] - 0.9 / lam) < 1e-9
    ), (c1, a1, c2, c9)
    assert abs(twice[0] / c1[0] - lam) < 1e-9  # M0 / lambda passed as m0: CBF x lambda
    return (
        f"lambda {lam:g}: asl_cbf_pcasl {c:.2f}, asl_cbf_pasl {p:.2f} ml/100 g/min and asl_gkm_pcasl equal their closed forms; "
        f"fit_asl_multidelay returns CBF {c1[0]:.2f} (true {cbf:g}); 2 x lambda doubles CBF; dividing M0 by lambda as well gives {twice[0]:.2f}"
    )


def t_dce_units():
    """TR or T10 in ms warn (the value is kept: consistent ms with a relaxivity per ms is right); Ktrans can be
    read in 1/min from the result."""
    sig = np.full((2, 10), 100.0)
    sig[:, 3:] = 100.0 + 15.0 * np.arange(1, 8)
    ref, w0 = _warned(lambda: spgr_concentration(sig, 1.2, 0.0045, 12.0, 3.7, 3), "seconds")
    assert _warned(lambda: spgr_concentration(sig, 1.2, 4.5, 12.0, 3.7, 3), "seconds")[1], (
        "tr = 4.5 (ms) with t10 = 1.2 (s) gives no warning"
    )
    assert (
        _warned(lambda: spgr_concentration(sig, 1200.0, 0.0045, 12.0, 3.7, 3), "seconds")[1]
        and not w0
    )
    # all in ms, relaxivity per (mM ms)
    ms, w = _warned(lambda: spgr_concentration(sig, 1200.0, 4.5, 12.0, 3.7e-3, 3), "seconds")
    assert (
        w
        and np.allclose(ms[0], ref[0], rtol=1e-9)
        and ref[0][0, -1] > 0.1
        and raises(lambda: spgr_concentration(sig, 1.2, 0.0045, 12.0, 3.7, 0), "n_baseline")
    )
    t = np.arange(0, 300.0, 6.0)
    cp = _gamma_aif(t)
    ct = np.array([_tissue_quadrature(t, 0.2, 0.3, 0.04)])
    plain = fit_tofts(t, ct, cp)
    r = fit_tofts(t, ct, cp, time_unit="s")
    rm = fit_tofts(t / 60, ct, cp, time_unit="min")
    assert sorted(plain) == ["kep", "ktrans", "rmse", "ve", "vp"] and all(
        np.array_equal(plain[k], r[k]) for k in plain
    )
    assert (
        np.array_equal(r["ktrans_per_min"], 60 * r["ktrans"])
        and abs(rm["ktrans_per_min"][0] / r["ktrans_per_min"][0] - 1) < 1e-6
    )
    assert (
        abs(r["ktrans_per_min"][0] / 0.2 - 1) < 0.03
        and abs(r["kep_per_min"][0] / (0.2 / 0.3) - 1) < 0.03
    )
    assert raises(lambda: fit_tofts(t, ct, cp, time_unit="min"), "other unit") and raises(
        lambda: fit_tofts(t / 60, ct, cp, time_unit="s"), "other unit"
    )
    assert raises(
        lambda: fit_tofts(t, np.tile(ct[0][:, None, None], (1, 4, 3)), cp), "LAST axis", "n_t"
    )
    return f"Ktrans {r['ktrans'][0]:.5f} per s is also returned as {r['ktrans_per_min'][0]:.3f} per min (true 0.200)"


def t_dce_aif_grid_delay_hematocrit():
    """Input function on its own fine grid, a bolus delay and a blood curve with hematocrit."""
    tf = np.arange(0, 301.0, 1.0)
    t = np.arange(0, 301.0, 12.0)
    truth = [(0.25, 0.30, 0.05), (0.08, 0.15, 0.02)]
    kt = np.array([p[0] for p in truth])
    ct = np.array([_tissue_quadrature(t, *p) for p in truth])
    coarse = np.abs(fit_tofts(t, ct, _gamma_aif(t))["ktrans"] * 60 / kt - 1).max()
    r = fit_tofts(t, ct, _gamma_aif(tf), t_aif=tf)
    fine = np.abs(r["ktrans"] * 60 / kt - 1).max()
    assert coarse > 0.02 and fine < 0.005 and "delay" not in r, (coarse, fine)
    ctd = np.array([_tissue_quadrature(t, *p, delay=5.0) for p in truth])
    r0 = fit_tofts(t, ctd, _gamma_aif(tf), t_aif=tf)
    rd = fit_tofts(t, ctd, _gamma_aif(tf), t_aif=tf, delay_grid=np.arange(-2.0, 9.0, 1.0))
    nodelay = np.abs(r0["ktrans"] * 60 / kt - 1).max()
    assert (
        nodelay > 0.10
        and np.abs(rd["ktrans"] * 60 / kt - 1).max() < 0.005
        and np.array_equal(rd["delay"], [5.0, 5.0])
    ), (nodelay, rd)
    rb = fit_tofts(t, ct, 0.6 * _gamma_aif(tf), t_aif=tf, hematocrit=0.4)
    assert np.abs(rb["ktrans"] * 60 / kt - 1).max() < 0.005
    same = fit_tofts(t, ct, _gamma_aif(t), t_aif=t, delay_grid=[0.0])
    base = fit_tofts(t, ct, _gamma_aif(t))
    assert all(np.array_equal(same[k], base[k]) for k in base)
    assert raises(
        lambda: fit_tofts(t, ct, _gamma_aif(tf), t_aif=tf, hematocrit=40), "fraction"
    ) and raises(lambda: fit_tofts(t, ct, _gamma_aif(tf[:200]), t_aif=tf[:200]), "cover")
    assert raises(lambda: fit_tofts(t, ct, _gamma_aif(tf)), "t_aif")
    return f"12 s frames, first pass of 8 s: Ktrans error {coarse:.1%} with the AIF at the frames, {fine:.2%} with t_aif; a 5 s delay costs {nodelay:.0%} without delay_grid"


def t_dce_linear_nd():
    """fit_tofts_linear accepts [..., n_t] like fit_tofts."""
    t = np.arange(0, 6, 2 / 60)
    cp = 5.0 * (t / 0.3) * np.exp(1 - t / 0.3)
    ct = tofts_concentration(t, cp, 0.25, 0.3, 0.05)
    k2, v2, p2 = fit_tofts_linear(t, np.tile(ct, (4, 1)), cp)
    k, v, p = fit_tofts_linear(t, np.tile(ct, (2, 2, 1)), cp)
    assert (
        k.shape == (2, 2)
        and np.array_equal(k.ravel(), k2)
        and np.array_equal(v.ravel(), v2)
        and abs(k[0, 0] / 0.25 - 1) < 0.03
    )
    assert raises(lambda: fit_tofts_linear(t, np.ones((len(t), 3)), cp), "LAST axis")
    return "image-shaped input returns image-shaped maps"


def t_api_contract():
    """What `--api` prints is enough to call each helper."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "qmri_fit.py")

    def api(*names):
        out = subprocess.run(
            [sys.executable, "-I", "-B", path, "--api", *names], capture_output=True, text=True
        )
        assert out.returncode == 0, out.stderr[-200:]
        return out.stdout

    brief = api()
    assert len(brief) < 10000, len(brief)
    blocks = {b.split("(")[0]: b for b in re.split(r"\n(?=[A-Za-z_][A-Za-z0-9_]*\()", brief)[1:]}
    timed = {"te", "tr", "ti", "ti1", "pld", "tau", "esp", "dwell", "t10", "label_duration"}
    unit = re.compile(r"\b(seconds?|ms|s|min)\b|unit of|time unit", re.I)
    for name, text in blocks.items():
        params = (
            set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", text.split("\n")[0].split("(", 1)[1])) & timed
        )
        assert not params or unit.search(text.split("\n", 1)[1]), (
            f"{name}: no unit for {sorted(params)} in the --api line"
        )
    full = api(*blocks)
    assert "[not described" not in full, re.findall(r"\[not described[^\]]*\]", full)
    for name in ("asl_cbf_pcasl", "asl_cbf_pasl", "asl_gkm_pcasl", "fit_asl_multidelay"):
        assert (
            "pass the tissue M0: lambda is applied here, do not divide M0 by lambda" in blocks[name]
        ), name
    for name, words in (
        ("fit_monoexp", ["R2* = 1 / T2*"]),
        (
            "fit_dictionary",
            ["nearest node unless interpolate=True", "do not write a per-voxel refinement"],
        ),
        ("fit_tofts", ["PLASMA", "per unit of t"]),
        ("epg_cpmg", ["ONE time unit"]),
    ):
        assert all(w in blocks[name] for w in words), name
    for name, words in (
        ("fit_monoexp", ["fit_fat_water()['r2s']", "ONE real noise component", "LAST"]),
        ("fit_vfa", ["actual / nominal", "LAST"]),
        ("ir_signal", ["TR - TI"]),
        ("fit_tofts", ["Cblood / (1 - Hct)", "t[0] is the start"]),
        ("fit_asl_multidelay", ["START of labelling", "END of labelling"]),
        ("asl_cbf_pcasl", ["END of labelling", "asl_effective_efficiency", "m0_finite_tr"]),
        ("spgr_concentration", ["1/(mM s)"]),
        ("bssfp_signal", ["exp(-i 2 pi off_resonance_hz t)"]),
    ):
        text = api(name)
        assert all(w in text for w in words), (name, [w for w in words if w not in text])
    # T2 << TR: free precession only
    s = [bssfp_signal(30.0, 0.5, 1.0, 0.01, te=te, off_resonance_hz=40.0) for te in (0.001, 0.002)]
    assert abs(np.angle(s[1] / s[0]) / (2 * np.pi * 0.001) + 40.0) < 1e-6
    return f"--api prints {len(brief)} characters; every time argument has its unit there; every argument is described under --api NAME"


def _warnings_ignored(test):
    """test, run with warnings ignored: its calls warn on purpose, and where it reads a warning it records it itself."""

    @functools.wraps(test)
    def quiet_test():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return test()

    return quiet_test


if __name__ == "__main__":
    run_tests(
        [
            t_noiseless_maps,
            t_bssfp_closed_form,
            t_dictionary_fit,
            t_epg_closed_forms,
            t_epg_dictionary,
            t_asl_consensus_cbf,
            t_tofts_linear,
            t_conv_exp_pwlinear,
            t_tofts_from_quadrature,
            t_spgr_concentration,
            t_asl_gkm_equals_consensus,
            t_asl_multidelay_effective_delays,
            t_asl_pairs_and_m0,
            t_dictionary_noise_floor,
            t_monoexp_rss_noise_floor,
            t_epg_dictionary_t1,
            t_asl_efficiency_and_slice_delays,
            *map(
                _warnings_ignored,
                [
                    t_ir_complex_phase,
                    t_ir_guards,
                    t_ir_signal_tr,
                    t_monoexp_power_floor,
                    t_monoexp_background_nan,
                    t_dictionary_rss_channels,
                    t_dictionary_interpolate,
                    t_dictionary_chunk,
                    t_dictionary_empty_voxels,
                    t_epg_vectorised,
                    t_asl_noise_voxels,
                    t_asl_units_rejected,
                    t_asl_reversed_and_grouping,
                    t_asl_partition_applied_once,
                    t_dce_units,
                    t_dce_aif_grid_delay_hematocrit,
                    t_dce_linear_nd,
                    t_api_contract,
                ],
            ),
        ],
        "all qmri_fit tests passed",
    )
