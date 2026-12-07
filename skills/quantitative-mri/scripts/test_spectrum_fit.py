"""Self-test for spectrum_fit.py (python test_spectrum_fit.py).

Values below are an arbitrary synthetic example (not taken from any organ, protocol or study):
1. an unregularized fine-grid NNLS spectrum is less stable than a regularized spectrum or a few atoms;
2. a misplaced fixed atom biases high-fraction tissue although pooled bias can look small;
3. calibrating the basis on pooled development curves finds a better atom and lowers the worst-group bias.
"""

import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from scipy.special import exp1

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _testkit import caught, raises, run_tests
from spectrum_fit import (
    adc_fit,
    background_sigma,
    calibrate_basis,
    fit_fixed_basis,
    fit_weights,
    floor_correct,
    fraction_below,
    recovery_test,
    stratified_recovery_test,
)

b = np.repeat([0, 150, 400, 900, 1600, 2500, 3500], [2, 3, 4, 4, 6, 6, 6]).astype(float)
cut = 0.9e-3
grid = np.geomspace(1e-5, 4e-3, 400)


def logn(med, s):
    w = np.exp(-0.5 * ((np.log(grid) - np.log(med)) / s) ** 2)
    return w / w.sum()


COMP = np.stack([logn(0.42e-3, 0.3), logn(1.5e-3, 0.2), logn(3.0e-3, 0.05)])


def make(rng, n, b, lo=(0.05, 0.25), hi=(0.45, 0.75)):
    g = rng.integers(0, 2, n)
    fs = np.where(g == 0, rng.uniform(*lo, n), rng.uniform(*hi, n))
    ff = rng.uniform(0.05, 0.15, n)
    f = np.stack([fs, 1 - fs - ff, ff], 1)
    w = f @ COMP
    return (
        w @ np.exp(-np.outer(grid, b)),
        (w[:, grid < cut]).sum(1),
        np.where(g == 0, "low", "high"),
    )


def make_pooled(rng, n, b):
    """Signals and truth of make(), without the group labels."""
    return make(rng, n, b)[:2]


few = [0.42e-3, 1.5e-3, 3.0e-3]
fine = np.geomspace(5e-5, 3.5e-3, 60)


def slow_few(M, b):
    return fraction_below(fit_weights(M, b, few), few, cut)


def slow_fine(M, b):
    return fraction_below(fit_weights(M, b, fine), fine, cut)


def slow_fine_regularized(M, b):
    return fraction_below(fit_weights(M, b, fine, lam=0.05, smooth=True), fine, cut)


def t_fine_grid_spread():
    """an unregularized fine-grid NNLS spectrum has a larger spread than a regularized spectrum or a few atoms"""
    r_few = recovery_test(make_pooled, slow_few, b, 0.02, n=600)
    r_fine = recovery_test(make_pooled, slow_fine, b, 0.02, n=600)
    r_reg = recovery_test(make_pooled, slow_fine_regularized, b, 0.02, n=600)
    assert r_few["sd"] < r_fine["sd"] and r_reg["sd"] < r_fine["sd"], (r_few, r_fine, r_reg)
    return "spread: few atoms %.3f, regularized fine grid %.3f, unregularized fine grid %.3f" % (
        r_few["sd"],
        r_reg["sd"],
        r_fine["sd"],
    )


def t_calibrated_atom_lowers_group_bias():
    """a misplaced fixed atom biases high-fraction tissue; calibrating the basis on pooled development curves finds the atom and lowers the worst-group bias"""
    # development curves: tissue-class averages from separate development data (high SNR after averaging). A curve is
    # the root of the mean POWER and sigma stays the SD of ONE voxel (0.02), not 0.02 / sqrt(400): the floor is
    # 2 sigma^2.
    rng = np.random.default_rng(7)
    dev = []
    for lo, hi in [
        ((0.08, 0.12), (0.08, 0.12)),
        ((0.25, 0.3), (0.25, 0.3)),
        ((0.6, 0.65), (0.6, 0.65)),
    ]:
        S, _, _ = make(rng, 400, b, lo, hi)
        dev.append(
            np.sqrt(
                (
                    np.abs(S + rng.normal(0, 0.02, S.shape) + 1j * rng.normal(0, 0.02, S.shape))
                    ** 2
                ).mean(0)
            )
        )
    cands = {
        f"slow={d * 1e3:.2f}": [d, 1.5e-3, 3.0e-3]
        for d in [0.2e-3, 0.3e-3, 0.42e-3, 0.55e-3, 0.7e-3]
    }
    cal = calibrate_basis(
        np.array(dev), b, cands, lambda w, D: fraction_below(w, D, cut), sigma=0.02
    )
    assert cal["best"] == "slow=0.42", cal["best"]

    def strat(D):
        return stratified_recovery_test(
            make,
            lambda M, bb: fraction_below(fit_fixed_basis(M, bb, D), D, cut),
            b,
            0.02,
            n=1500,
            seed=3,
        )

    def biases(s):
        return "pooled bias %+.3f, groups %s, worst %.3f" % (
            s["bias"],
            {k: round(v["bias"], 3) for k, v in s["groups"].items()},
            s["worst_abs_bias"],
        )

    s_bad, s_good = strat([0.2e-3, 1.5e-3, 3.0e-3]), strat(cands[cal["best"]])
    assert s_good["worst_abs_bias"] < s_bad["worst_abs_bias"] and abs(
        s_bad["groups"]["high"]["bias"]
    ) > abs(s_bad["groups"]["low"]["bias"])
    ranking = [(e["name"], round(e["residual_rms"], 5)) for e in cal["ranked"]]
    return f"calibration ranking: {ranking}; misplaced atom: {biases(s_bad)}; calibrated atom: {biases(s_good)}"


def t_conventional_adc_range():
    """two compartments: the ADC over every shell up to b 3000 is lower than the ADC over b <= 1000"""
    bb = np.array([0, 0, 500, 1000, 1500, 2000, 3000])
    S = np.exp(-bb * 1.5e-3)[None] * 0.5 + np.exp(-bb * 0.3e-3)[None] * 0.5
    a1 = adc_fit(S, bb, bmax=1000)[0]
    a_all = adc_fit(S, bb, bmax=3000)[0]
    assert a_all < a1, (a1, a_all)
    return "adc_fit: ADC(b<=1000) %.2e mm2/s vs all shells %.2e" % (a1, a_all)


def t_retest_stability():
    """voxelwise test-retest stability from two noise realizations: fewer voxels change by more than 0.1 with the regularized fine grid"""
    st_fine = stratified_recovery_test(make_pooled, slow_fine, b, 0.02, n=600, retest_tol=0.1)
    st_reg = stratified_recovery_test(
        make_pooled, slow_fine_regularized, b, 0.02, n=600, retest_tol=0.1
    )
    assert st_reg["retest_frac_over_tol"] < st_fine["retest_frac_over_tol"]
    return f"retest check: unregularized fine grid {st_fine['retest_frac_over_tol']:.2f} vs regularized {st_reg['retest_frac_over_tol']:.2f} of voxels change by > 0.1"


# ---- Noise floor, root-sum-of-squares, shapes and units. Truth is the closed form S0 exp(-b D); the forward model is
# ---- written out here (complex Gaussian noise per channel, magnitude or root-sum-of-squares) and shares no code with
# ---- the helpers.
SIG = 1.0  # SD of one real noise component of one channel
ADC = 1.0e-3


def _rss(rng, amplitude, n, n_channels):
    """Magnitude (n, n_b) of n_channels channels, each with amplitude / sqrt(n_channels) and noise SD SIG per real part."""
    z = (amplitude / np.sqrt(n_channels))[None, None, :] + SIG * (
        rng.normal(size=(n, n_channels, len(amplitude)))
        + 1j * rng.normal(size=(n, n_channels, len(amplitude)))
    )
    return np.sqrt((np.abs(z) ** 2).sum(1))


def _below_1p2(w, D):
    """Target for calibrate_basis: the fraction of the weight below 1.2e-3 mm2/s."""
    return fraction_below(w, D, 1.2e-3)


def t_background_sigma_channels():
    """background_sigma returns sigma within 2 % on the background of 1, 8 and 32 channels"""
    rng = np.random.default_rng(21)
    for L in (1, 8, 32):
        bg = _rss(rng, np.zeros(1), 40000, L)[:, 0]
        s = background_sigma(bg, np.ones(40000, bool), n_channels=L)
        assert abs(s / SIG - 1) < 0.02, (L, s)
    # 32 channels read as one: far too large
    assert background_sigma(bg, np.ones(40000, bool)) > 5 * SIG


def t_log_fit_gate_and_floor_corrected_input():
    """one channel: the plain fit is within 2 % in the mean at 4.4 sigma and biased at 1.5 sigma; floor-corrected voxels that became 0 return NaN with a warning"""
    rng = np.random.default_rng(22)
    bb = np.array([0.0, 300.0, 600.0])
    M = _rss(rng, 8.0 * SIG * np.exp(-bb * ADC), 100000, 1)  # 4.4 sigma at the highest b
    assert abs(adc_fit(M, bb).mean() / ADC - 1) < 0.02
    # 1.5 sigma at the highest b
    low = _rss(rng, 1.5 * SIG * np.exp((bb.max() - bb) * ADC), 100000, 1)
    assert adc_fit(low, bb).mean() / ADC - 1 < -0.05
    fc = caught(lambda: floor_correct(M, SIG, averaged=False))[0]
    zeroed = (fc == 0).any(1)
    assert 0.0002 < zeroed.mean() < 0.005
    a, msgs = caught(lambda: adc_fit(fc, bb))
    assert np.isnan(a[zeroed]).all() and np.isfinite(a[~zeroed]).all(), (
        "voxels with a zero sample must be NaN: mean %+.3f" % (a.mean() / ADC - 1)
    )
    assert any("non-positive" in m and str(int(zeroed.sum())) in m for m in msgs), msgs


def t_adc_root_sum_of_squares():
    """8-channel root-sum-of-squares, 4.5 sigma at the highest b: plain fit below -15 %, adc_fit(noise_sigma, n_channels) within 2 % (mean and median)"""
    rng = np.random.default_rng(23)
    bb = np.array([0.0, 300.0, 600.0, 1500.0])
    M = _rss(rng, 20.0 * SIG * np.exp(-bb * ADC), 20000, 8)
    assert np.median(adc_fit(M, bb)) / ADC - 1 < -0.15
    a = adc_fit(M, bb, noise_sigma=SIG, n_channels=8)
    assert abs(np.mean(a) / ADC - 1) < 0.02 and abs(np.median(a) / ADC - 1) < 0.02, (
        np.mean(a) / ADC - 1,
        np.median(a) / ADC - 1,
    )
    # sigma map, image shape
    img = adc_fit(
        M.reshape(20, 10, 100, 4), bb, noise_sigma=np.full((20, 10, 100), SIG), n_channels=8
    )
    assert img.shape == (20, 10, 100) and np.array_equal(img.ravel(), a)
    # no dependence on the signal scale
    assert np.allclose(
        adc_fit(1e3 * M[:50], bb, noise_sigma=1e3 * SIG, n_channels=8), a[:50], rtol=1e-6
    )
    # b in ms/um2 -> um2/ms
    assert np.allclose(
        adc_fit(M[:50], bb / 1e3, noise_sigma=SIG, n_channels=8), 1e3 * a[:50], rtol=1e-6
    )


def t_adc_one_channel_noise_aware():
    """one channel, 4.5 sigma at the highest b, four b-values: adc_fit(noise_sigma=) keeps the mean within 2 %; two b-values match the closed form; a voxel under the floor is NaN"""
    rng = np.random.default_rng(24)
    bb = np.array([0.0, 300.0, 600.0, 1500.0])
    M = _rss(rng, 20.0 * SIG * np.exp(-bb * ADC), 20000, 1)
    a = adc_fit(M, bb, noise_sigma=SIG, n_channels=1)
    assert abs(np.mean(a) / ADC - 1) < 0.02, np.mean(a) / ADC - 1
    # two b-values: closed form ln((P0 - c) / (P1 - c)) / (2 db)
    two = np.array([[10.0, 4.0], [10.0, 1.2], [0.0, 0.0]]) * SIG
    a2, msgs = caught(lambda: adc_fit(two, [0.0, 600.0], noise_sigma=SIG))
    assert abs(a2[0] / (np.log((100.0 - 2) / (16.0 - 2)) / (2 * 600.0)) - 1) < 1e-6, a2
    # 1.2^2 < 2 sigma^2; all zero
    assert np.isnan(a2[1]) and np.isnan(a2[2]) and any("1 have no finite ADC" in m for m in msgs), (
        a2,
        msgs,
    )


def t_power_average_then_floor_correct():
    """documented region route at low SNR (8 channels, S0 = 8 sigma): average the power, floor_correct(..., n_channels, averaged=True), then adc_fit: within 2 %"""
    rng = np.random.default_rng(25)
    bb = np.array([0.0, 300.0, 600.0])
    # 200 regions of 100 voxels
    M = _rss(rng, 8.0 * SIG * np.exp(-bb * ADC), 20000, 8).reshape(200, 100, 3)
    curve = floor_correct(np.sqrt(np.mean(M**2, axis=1)), SIG, n_channels=8, averaged=True)
    a = adc_fit(curve, bb)
    assert abs(a.mean() / ADC - 1) < 0.02, a.mean() / ADC - 1
    assert adc_fit(np.mean(M, axis=1), bb).mean() / ADC - 1 < -0.2  # mean magnitude, no correction


def t_adc_shapes_and_b_units():
    """adc_fit takes images (..., n_b), b-values in ms/um2, and names the layout when the b axis is not last"""
    bb = np.r_[0, 0, np.repeat([200.0, 500.0, 1000.0], 4)]
    S = 3.0 * np.exp(-0.9e-3 * bb)
    a = adc_fit(np.tile(S, (4, 5, 3, 1)), bb)
    assert a.shape == (4, 5, 3) and np.allclose(a, 0.9e-3, rtol=1e-9)
    assert abs(adc_fit(np.exp(-0.9 * np.array([0, 0.2, 0.4]))[None], [0, 0.2, 0.4])[0] - 0.9) < 1e-9
    assert raises(lambda: adc_fit(np.tile(S[:, None, None], (1, 4, 5)), bb), "LAST")
    assert raises(lambda: adc_fit(S[None], np.zeros(len(bb))), "two distinct")


def t_fraction_basis_units():
    """fit_fixed_basis and fit_weights refuse a basis or b-values in the wrong unit and keep the right call unchanged"""
    bb = np.r_[0, 0, 10, 20, 50, 100, 200, 400, 600, 800, 1000.0]
    Dset = np.array([1.0e-3, 30e-3])
    S = np.array([[0.85, 0.15]]) @ np.exp(-np.outer(Dset, bb))
    assert raises(lambda: fit_fixed_basis(S, bb, Dset * 1e3), "reciprocal units"), (
        "a basis in um2/ms with b in s/mm2 must raise, not return fractions"
    )
    # b in ms/um2, basis in mm2/s
    assert raises(lambda: fit_fixed_basis(S, bb / 1e3, Dset), "reciprocal units")
    assert raises(lambda: fit_weights(S, bb, Dset * 1e3), "reciprocal units")
    assert np.allclose(fit_fixed_basis(S, bb, Dset), [[0.85, 0.15]], atol=1e-8)
    # both in the other unit pair
    assert np.allclose(fit_fixed_basis(S, bb / 1e3, Dset * 1e3), [[0.85, 0.15]], atol=1e-8)
    assert raises(lambda: fit_weights(np.tile(S, (2, 3, 1)), bb, Dset), "n_voxels")


def t_fixed_basis_root_sum_of_squares():
    """fit_fixed_basis(sigma, n_channels=8) on 8-channel data: slow fraction within 0.03 of 0.30; the one-channel floor leaves it above 0.38"""
    rng = np.random.default_rng(26)
    Dset = np.array([0.5e-3, 2.5e-3])
    f = np.array([0.3, 0.7])
    bb = np.repeat([0.0, 500.0, 1000.0, 2000.0, 3000.0], [2, 2, 2, 4, 4])
    M = _rss(rng, 30.0 * SIG * (f @ np.exp(-np.outer(Dset, bb))), 3000, 8)
    assert fit_fixed_basis(M, bb, Dset, sigma=SIG)[:, 0].mean() > 0.38
    assert abs(fit_fixed_basis(M, bb, Dset, sigma=SIG, n_channels=8)[:, 0].mean() - 0.30) < 0.03
    cal8 = calibrate_basis(
        np.sqrt(np.mean(M.reshape(30, 100, -1) ** 2, 1)),
        bb,
        {"true": Dset, "slow x2": [1.0e-3, 2.5e-3]},
        _below_1p2,
        sigma=SIG,
        n_channels=8,
    )
    assert (
        cal8["best"] == "true" and abs(np.mean(cal8["ranked"][0]["target_per_curve"]) - 0.30) < 0.02
    )


# ---- floor_correct on single voxels, the 3 sigma rule of the log fit, bounds in both units. Fixtures: one channel,
# ---- ADC 1.0e-3 mm2/s, b 0/250/500/750/1000 s/mm2, signal at the highest b of 2 sigma (low) and 5 sigma (moderate).
B5 = np.array([0.0, 250.0, 500.0, 750.0, 1000.0])


def _voxels(rng, at_highest_b, n, n_channels=1):
    """Magnitudes (n, 5) of a mono-exponential decay with ADC and an amplitude of at_highest_b sigma at b = 1000."""
    return _rss(rng, at_highest_b * SIG * np.exp((B5.max() - B5) * ADC), n, n_channels)


def t_floor_correct_averaged_not_stated():
    """floor_correct without averaged= warns once per call, asks for averaged=True or False and gives the number of non-zero samples set to 0 when there is one; the values are sqrt(max(M^2 - 2 n sigma^2, 0)); another value of averaged raises"""
    rng = np.random.default_rng(141)
    M = _voxels(rng, 2.0, 20000)
    power = np.sqrt(np.mean(M.reshape(200, 100, 5) ** 2, axis=1))
    assert (power**2 > 2 * SIG**2).all()
    curve, msgs = caught(lambda: floor_correct(power, SIG))
    assert len(msgs) == 1, "%d warnings from floor_correct(power, sigma) without averaged=" % len(
        msgs
    )
    assert (
        all(w in msgs[0] for w in ("not stated", "averaged=True", "averaged=False"))
        and "set to 0" not in msgs[0]
    ), msgs
    assert np.array_equal(curve, np.sqrt(power**2 - 2 * SIG**2))
    n0 = int((M**2 < 2 * SIG**2).sum())
    assert 0.03 < n0 / M.size < 0.08, n0
    fc, msgs = caught(lambda: floor_correct(M, SIG))
    assert (
        len(msgs) == 1
        and "not stated" in msgs[0]
        and ("%d of %d samples" % (n0, M.size)) in msgs[0]
    ), msgs
    assert np.array_equal(fc, np.sqrt(np.clip(M**2 - 2 * SIG**2, 0, None)))
    assert raises(lambda: floor_correct(M, SIG, averaged="yes"), "averaged") and raises(
        lambda: floor_correct(M, SIG, averaged=1), "averaged"
    )


def t_floor_correct_single_voxels_stated():
    """floor_correct(..., averaged=False) gives one warning with the cost before a log fit (+3.9 %, +7.5 %), the call adc_fit(noise_sigma=) and the number of non-zero samples set to 0 (1 and 8 channels; zeros on input are not counted); values as without the keyword"""
    rng = np.random.default_rng(141)
    M = _voxels(rng, 2.0, 20000)
    n0 = int((M**2 < 2 * SIG**2).sum())
    fc, msgs = caught(lambda: floor_correct(M, SIG, averaged=False))
    assert len(msgs) == 1 and all(
        w in msgs[0]
        for w in (
            "averaged=False",
            "+3.9 %",
            "+7.5 %",
            "noise_sigma=sigma",
            "averaged=True",
            "%d of %d samples" % (n0, M.size),
        )
    ), msgs
    assert np.array_equal(fc, caught(lambda: floor_correct(M, SIG))[0]) and np.array_equal(
        fc, np.sqrt(np.clip(M**2 - 2 * SIG**2, 0, None))
    )
    high = _voxels(rng, 12.0, 2000)
    assert (high**2 > 2 * SIG**2).all()  # nothing under the floor: still one warning, no count
    _, msgs = caught(lambda: floor_correct(high, SIG, averaged=False))
    assert len(msgs) == 1 and "+3.9 %" in msgs[0] and "set to 0" not in msgs[0], msgs
    M8 = _voxels(rng, 4.0, 5000, 8)
    n8 = int((M8**2 < 16 * SIG**2).sum())
    assert n8 > 50, n8  # 8 channels: floor 2 x 8 sigma^2
    fc8, msgs = caught(lambda: floor_correct(M8, SIG, n_channels=8, averaged=False))
    assert (
        len(msgs) == 1
        and ("%d of %d samples" % (n8, M8.size)) in msgs[0]
        and np.array_equal(fc8, np.sqrt(np.clip(M8**2 - 16 * SIG**2, 0, None)))
    ), msgs
    Mz = M.copy()
    Mz[:500] = 0.0
    nz = int((M[500:] ** 2 < 2 * SIG**2).sum())  # 500 masked voxels: not counted
    assert ("%d of %d samples" % (nz, M.size)) in caught(
        lambda: floor_correct(Mz, SIG, averaged=False)
    )[1][0]


def t_floor_correct_averaged_power_stated():
    """floor_correct(..., averaged=True) is silent for the power of 100 voxels (2 and 5 sigma at the highest b, 1 and 8 channels) and warns once, with the number, when an averaged sample lies under the floor; values as without the keyword; fit_fixed_basis(sigma=) and calibrate_basis(sigma=) stay silent, values unchanged"""
    rng = np.random.default_rng(142)
    for hi, L in ((2.0, 1), (5.0, 1), (6.0, 8)):
        power = np.sqrt(np.mean(_voxels(rng, hi, 20000, L).reshape(200, 100, 5) ** 2, axis=1))
        curve, msgs = caught(lambda: floor_correct(power, SIG, n_channels=L, averaged=True))
        assert (
            not msgs
            and (curve > 0).all()
            and np.array_equal(curve, caught(lambda: floor_correct(power, SIG, n_channels=L))[0])
        ), (hi, L, msgs)
    # regions without signal: mean power 2 sigma^2
    noise = np.sqrt(np.mean(_rss(rng, np.zeros(5), 20000, 1).reshape(200, 100, 5) ** 2, axis=1))
    nn = int((noise**2 < 2 * SIG**2).sum())
    assert 300 < nn < 700, nn
    out, msgs = caught(lambda: floor_correct(noise, SIG, averaged=True))
    assert (
        len(msgs) == 1
        and ("%d of %d samples" % (nn, noise.size)) in msgs[0]
        and "holds no signal" in msgs[0]
    ), msgs
    assert (
        np.array_equal(out, np.sqrt(np.clip(noise**2 - 2 * SIG**2, 0, None)))
        and not caught(lambda: floor_correct(np.zeros((4, 5)), SIG, averaged=True))[1]
    )
    Dset = np.array([0.5e-3, 2.5e-3])
    M = _voxels(rng, 2.0, 2000)
    fc = np.sqrt(np.clip(M**2 - 2 * SIG**2, 0, None))
    assert (fc == 0).any()
    w, msgs = caught(lambda: fit_fixed_basis(M, B5, Dset, sigma=SIG))
    assert not msgs and np.array_equal(w, fit_fixed_basis(fc, B5, Dset)), msgs
    cands = {"one": Dset, "two": [1.0e-3, 2.5e-3]}
    cal, msgs = caught(lambda: calibrate_basis(M[:50], B5, cands, _below_1p2, sigma=SIG))
    assert (
        not msgs
        and cal["ranked"][0]["target_per_curve"]
        == calibrate_basis(fc[:50], B5, cands, _below_1p2)["ranked"][0]["target_per_curve"]
    ), msgs


def t_averaged_curve_takes_the_voxel_sigma():
    """curve of a region = root of the mean POWER with the sigma of ONE voxel: slow fraction 0.30 within 0.01 from fit_fixed_basis and calibrate_basis, true basis ranked first; with sigma / sqrt(100) it stays above 0.39 and a wrong basis ranks first, the mean magnitude with sigma / sqrt(100) above 0.36; both docstrings say so"""
    rng = np.random.default_rng(37)
    Dset = np.array([0.5e-3, 2.5e-3])
    bb = np.array([0.0, 500.0, 1000.0, 2000.0, 3000.0])
    # 60 regions of 100 voxels, 0.67 sigma at the highest b
    M = _rss(
        rng, 10.0 * SIG * (np.array([0.3, 0.7]) @ np.exp(-np.outer(Dset, bb))), 6000, 1
    ).reshape(60, 100, 5)
    power = np.sqrt(np.mean(M**2, axis=1))
    magn = np.mean(M, axis=1)

    def slow(S, s):
        return float(fit_fixed_basis(S, bb, Dset, sigma=s)[:, 0].mean())

    got = (slow(power, SIG), slow(power, SIG / 10), slow(magn, SIG / 10))
    assert abs(got[0] - 0.30) < 0.01 and got[1] > 0.39 and got[2] > 0.36, got
    cands = {"slow 0.5": Dset, "slow 0.3": [0.3e-3, 2.5e-3], "slow 0.8": [0.8e-3, 2.5e-3]}
    good = calibrate_basis(power, bb, cands, _below_1p2, sigma=SIG)
    bad = calibrate_basis(power, bb, cands, _below_1p2, sigma=SIG / 10)
    assert (
        good["best"] == "slow 0.5"
        and abs(np.mean(good["ranked"][0]["target_per_curve"]) - 0.30) < 0.01
        and bad["best"] != "slow 0.5"
    ), (good["best"], bad["best"])
    for fn in (fit_fixed_basis, calibrate_basis):
        assert "ONE voxel" in fn.__doc__ and "POWER" in fn.__doc__, (
            fn.__name__
            + ": the docstring does not say that sigma is the SD of ONE voxel and the curve the root of the mean POWER"
        )


def t_floor_correct_per_voxel_before_log_fit():
    """mean ADC error of four routes at 5 and 2 sigma at the highest b (40 000 voxels each): floor_correct per voxel then the log fit is too high and the worst (+3.9, +7.5 %), then adc_fit(noise_sigma=) (+0.7, +6.3 %), no correction (0.0, -2.2 %), power of 100 voxels (0.0, +0.2 %)"""
    for seed, hi, band in (
        (
            33,
            5.0,
            {
                "a": (-0.004, 0.004),
                "b": (0.033, 0.046),
                "c": (0.003, 0.012),
                "d": (-0.01, 0.01),
                "nan": (0.0, 0.0005),
            },
        ),
        (
            34,
            2.0,
            {
                "a": (-0.030, -0.014),
                "b": (0.062, 0.088),
                "c": (0.052, 0.071),
                "d": (-0.01, 0.01),
                "nan": (0.24, 0.28),
            },
        ),
    ):
        rng = np.random.default_rng(seed)
        M = _voxels(rng, hi, 40000)
        fc = caught(lambda: floor_correct(M, SIG, averaged=False))[0]
        got = {
            "a": adc_fit(M, B5),
            "b": caught(lambda: adc_fit(fc, B5))[0],
            "c": caught(lambda: adc_fit(M, B5, noise_sigma=SIG))[0],
            "d": adc_fit(
                floor_correct(
                    np.sqrt(np.mean(M.reshape(400, 100, 5) ** 2, axis=1)), SIG, averaged=True
                ),
                B5,
            ),
        }
        # NaN marks only the voxels with a sample at 0
        assert np.array_equal(np.isnan(got["b"]), (fc == 0).any(1))
        err = {k: float(np.nanmean(v) / ADC - 1) for k, v in got.items()}
        err["nan"] = float(np.isnan(got["b"]).mean())
        for k, (lo, hi_) in band.items():
            assert lo <= err[k] <= hi_, "%g sigma, route %s: %+.4f outside %s" % (
                hi,
                k,
                err[k],
                (lo, hi_),
            )
        assert (
            err["b"] > err["c"] > abs(err["a"])
            and err["b"] > abs(err["d"])
            and np.nanmedian(got["b"]) > ADC
        ), err
        # on the same voxels: corrected above uncorrected
        assert np.nanmean(got["b"][~np.isnan(got["b"])]) > np.mean(got["a"][~np.isnan(got["b"])])


def t_log_fit_bias_numbers():
    """numbers of the adc_fit docstring (one channel, D 0.8e-3, b 0/500/1000): mean bias of the log fit within 0.2 % from 3 sigma at the highest b, -2 % at 2.2 sigma, -11 % at 1.5 sigma; closed form E[ln M] = ln A + E1(A^2 / 2 sigma^2) / 2, simulation of 400 000 voxels within 4 standard errors of it"""
    Dv = 0.8e-3
    bb = np.array([0.0, 500.0, 1000.0])
    c = (bb - bb.mean()) / np.sum((bb - bb.mean()) ** 2)  # slope = sum c ln M

    def closed(hi):
        return float(-np.sum(c * exp1((hi * np.exp((bb.max() - bb) * Dv)) ** 2 / 2) / 2) / Dv)

    assert all(-0.002 < closed(h) <= 0 for h in np.arange(3.0, 12.01, 0.25)), closed(3.0)
    assert round(100 * closed(2.2)) == -2 and round(100 * closed(1.5)) == -11, (
        closed(2.2),
        closed(1.5),
    )
    rng = np.random.default_rng(36)
    n = 400000
    for hi in (3.0, 2.2, 1.5):
        e = adc_fit(_rss(rng, hi * SIG * np.exp((bb.max() - bb) * Dv), n, 1), bb) / Dv - 1
        assert abs(e.mean() - closed(hi)) < 4 * e.std() / np.sqrt(n), (
            "%g sigma: simulated %+.4f, closed form %+.4f, standard error %.4f"
            % (hi, e.mean(), closed(hi), e.std() / np.sqrt(n))
        )


def t_md_bounds_in_both_units():
    """plausibility bounds of an MD or ADC map: 0.0001:0.004 in mm2/s are 0.1:4 in um2/ms (b in ms/um2); each map passes its own bounds and fails the other ones, also through finish_check.py --range when it is installed next to this skill"""
    bb = np.array([0.0, 300.0, 600.0])
    d = np.linspace(0.12e-3, 0.22e-3, 60)
    S = 100.0 * np.exp(-d[:, None] * bb)  # 60 voxels, median 0.17e-3
    mm, um = adc_fit(S, bb), adc_fit(S, bb / 1000.0)
    assert (
        np.allclose(um, 1000.0 * mm, rtol=1e-9)
        and 0.0001 <= np.median(mm) <= 0.004
        and 0.1 <= np.median(um) <= 4
    )
    assert not 0.1 <= np.median(mm) <= 4 and not 0.0001 <= np.median(um) <= 0.004
    check = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "..",
        "mri-research-workflow",
        "scripts",
        "finish_check.py",
    )
    if not os.path.exists(check):
        raise unittest.SkipTest(
            "finish_check.py is not installed next to this skill; bounds compared with the medians only"
        )
    with tempfile.TemporaryDirectory() as tmp:
        np.save(os.path.join(tmp, "md_mm2s.npy"), mm)
        np.save(os.path.join(tmp, "md_um2ms.npy"), um)
        # a range alone tests unit and scale: in range gives a PASS median line and no FAIL line (the last line is
        # not ALL PASS, status 2, because no result check ran); out of range gives a FAIL median line, status 1
        for spec, inside in (
            ("md_mm2s.npy:0.0001:0.004", True),
            ("md_um2ms.npy:0.1:4", True),
            ("md_mm2s.npy:0.1:4", False),
            ("md_um2ms.npy:0.0001:0.004", False),
        ):
            r = subprocess.run(
                [sys.executable, "-I", "-B", check, "--root", tmp, "--range", spec],
                capture_output=True,
                text=True,
            )
            ok = (
                (
                    r.returncode == 2
                    and "PASS median" in r.stdout
                    and "FAIL" not in r.stdout
                    and "ALL PASS" not in r.stdout
                )
                if inside
                else (r.returncode == 1 and "FAIL median" in r.stdout)
            )
            assert ok, (spec, r.returncode, r.stdout[-200:], r.stderr[-200:])


if __name__ == "__main__":
    run_tests(
        [
            t_fine_grid_spread,
            t_calibrated_atom_lowers_group_bias,
            t_conventional_adc_range,
            t_retest_stability,
            t_background_sigma_channels,
            t_log_fit_gate_and_floor_corrected_input,
            t_adc_root_sum_of_squares,
            t_adc_one_channel_noise_aware,
            t_power_average_then_floor_correct,
            t_adc_shapes_and_b_units,
            t_fraction_basis_units,
            t_fixed_basis_root_sum_of_squares,
            t_floor_correct_averaged_not_stated,
            t_floor_correct_single_voxels_stated,
            t_floor_correct_averaged_power_stated,
            t_averaged_curve_takes_the_voxel_sigma,
            t_floor_correct_per_voxel_before_log_fit,
            t_log_fit_bias_numbers,
            t_md_bounds_in_both_units,
        ],
        "all spectrum_fit tests passed",
    )
