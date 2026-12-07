"""Tests for fatwater_lib (python test_fatwater_lib.py; prints one PASS or FAIL line per test, exit status 1 on FAIL).
Part 1: isolated vials 0-100% fat, smooth field, 1.5 T and 3 T. Part 2: noiseless data, a field across half the alias
period, defaults, layout and unit errors, residual and R2* flag; its truth signals are written out here in closed form."""

import os
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _testkit import caught, raises, run_tests
from fatwater_lib import (
    FAT_AMPLITUDES,
    FAT_PPM_REL_WATER,
    fat_basis,
    fat_fraction,
    fat_offsets_hz,
    fit_fat_water,
    spgr_weight,
)


# ---- Part 1. Vials simulated with the forward helpers of fatwater_lib (fat_offsets_hz, fat_basis, spgr_weight).
def phantom(n=64):
    yy, xx = np.mgrid[0:n, 0:n] / n - 0.5
    labels = np.zeros((n, n), int)
    pdff = np.array([0, 4, 17, 33, 48, 66, 87, 100], float)
    r2s = np.array([22, 58, 37, 115, 47, 83, 145, 52], float)
    spots = [(i // 3 - 1, i % 3 - 1) for i in range(9) if i != 4]
    for i, (a, b) in enumerate(spots):
        cy, cx = a * 0.3, b * 0.3
        labels[(yy - cy) ** 2 + (xx - cx) ** 2 < 0.1**2] = i + 1  # isolated vials in air
    return labels, pdff, r2s, yy, xx


def simulate(field_T, te, flip, tr, t1w, t1f, b1amp, field_scale, sigma, seed):
    rng = np.random.default_rng(seed)
    labels, pdff, r2s, yy, xx = phantom()
    off = fat_offsets_hz(field_T, FAT_PPM_REL_WATER)
    psi = field_scale * (0.6 + 0.8 * xx - 0.9 * yy**2 + 0.4 * xx * yy)  # smooth field (Hz)
    b1 = 1 + b1amp * (xx + 0.5 * yy)
    rho_f = np.zeros(labels.shape)
    rho_w = np.zeros(labels.shape)
    r2 = np.zeros(labels.shape)
    for i in range(len(pdff)):
        m = labels == i + 1
        rho_f[m] = pdff[i] / 100
        rho_w[m] = 1 - pdff[i] / 100
        r2[m] = r2s[i]
    W = rho_w * spgr_weight(flip, tr, t1w, b1)
    F = rho_f * spgr_weight(flip, tr, t1f, b1)
    ph0 = np.exp(1j * 0.7 * (xx - yy))
    fb = fat_basis(te, off, FAT_AMPLITUDES)
    sig = (
        (W[None] + F[None] * fb[:, None, None])
        * np.exp(-r2[None] * te[:, None, None])
        * np.exp(1j * 2 * np.pi * psi[None] * te[:, None, None])
        * ph0[None]
    )
    sig = sig + sigma * (rng.normal(size=sig.shape) + 1j * rng.normal(size=sig.shape))
    return sig, labels, pdff, r2s, b1, off


# field, echo times, flip, TR, T1 water, T1 fat, B1 spread, field scale (Hz), noise
VIAL_CASES = [
    (3.0, 1.05e-3 + 0.9e-3 * np.arange(6), 5.0, 7.5e-3, 1.0, 0.35, 0.14, 150.0, 0.004),
    (1.5, 1.3e-3 + 2.2e-3 * np.arange(6), 15.0, 14e-3, 0.8, 0.3, 0.11, 80.0, 0.004),
    (3.0, 1.0e-3 + 1.3e-3 * np.arange(5), 3.0, 7e-3, 1.2, 0.4, 0.18, -120.0, 0.0015),
    # swap-prone: 4 echoes
    (1.5, 1.2e-3 + 2.3e-3 * np.arange(4), 10.0, 10e-3, 1.0, 0.3, 0.09, 115.0, 0.004),
]


def test_isolated_vials():
    found = []
    for k, (B0, te, flip, tr, t1w, t1f, b1amp, fs, sigma) in enumerate(VIAL_CASES):
        sig, labels, pdff, r2s, b1, off = simulate(B0, te, flip, tr, t1w, t1f, b1amp, fs, sigma, k)
        t0 = time.time()
        res = fit_fat_water(sig, te, off, FAT_AMPLITUDES, mask=labels > 0)
        ff = fat_fraction(res["water_real"], res["fat_real"], flip, tr, t1w, t1f, b1)
        ff_signal = res["pdff_uncorrected"]
        err = [np.median(ff[labels == i + 1]) - pdff[i] for i in range(len(pdff))]
        rerr = [np.median(res["r2s"][labels == i + 1]) - r2s[i] for i in range(len(pdff))]
        assert max(abs(e) for e in err) < 1.0, (B0, np.round(err, 2))
        assert all(abs(e) <= max(7, 0.12 * r) for e, r in zip(rerr, r2s)), (B0, np.round(rerr, 1))
        biased = max(abs(np.median(ff_signal[labels == i + 1]) - pdff[i]) for i in range(len(pdff)))
        with warnings.catch_warnings():
            # complex input on purpose: fat_fraction warns about the magnitude fallback
            warnings.simplefilter("ignore")
            magd = max(
                abs(
                    np.median(
                        fat_fraction(res["water"], res["fat"], flip, tr, t1w, t1f, b1)[
                            labels == i + 1
                        ]
                    )
                    - pdff[i]
                )
                for i in (0, len(pdff) - 1)
            )
        found.append(
            f"{B0} T, {len(te)} echoes: max |PDFF error| {max(abs(e) for e in err):.2f} pp, max |R2* error| "
            f"{max(abs(e) for e in rerr):.1f} 1/s (without T1/flip correction {biased:.1f} pp; magnitude discrimination at 0/100 %: {magd:.1f} pp), {time.time() - t0:.1f} s"
        )
        if k == 0:
            small = fit_fat_water(sig, te, off, FAT_AMPLITUDES, mask=labels > 0, chunk=700)
            assert np.allclose(small["field_hz"], res["field_hz"]) and np.allclose(
                small["fat_real"], res["fat_real"]
            )
        # voxelwise argmin alone swaps some vials (the failure mode the regularized choice prevents)
        if k == 3:
            alt = fit_fat_water(sig, te, off, FAT_AMPLITUDES, mask=labels > 0, penalty=0.0)
            swap = max(
                abs(
                    np.median(
                        fat_fraction(alt["water_real"], alt["fat_real"], flip, tr, t1w, t1f, b1)[
                            labels == i + 1
                        ]
                    )
                    - pdff[i]
                )
                for i in range(len(pdff))
            )
            assert swap > 1.5, swap
            found.append(f"without the smooth-field choice the worst vial is off by {swap:.1f} pp")
    return (
        "isolated vials 0-100% fat at 1.5 T and 3 T within 1 pp and R2* within max(7 1/s, 12%): "
        + "; ".join(found)
    )


# ---- Part 2. Truth: water (1 - pd/100) and fat (pd/100) with the six-peak spectrum, typed here (no helper of fatwater_lib).
PPM = np.array([-3.80, -3.40, -2.60, -1.94, -0.39, 0.60])
AMP = np.array([0.087, 0.693, 0.128, 0.004, 0.039, 0.048])
GYRO_MHZ = 42.577478518  # MHz/T, the constant of the module
FREQ_MHZ = 85.0  # an imaging frequency, MHz (FREQ_MHZ / GYRO_MHZ tesla)
TE3 = 0.9e-3 + 0.8e-3 * np.arange(6)
TE15 = 1.5e-3 + 1.6e-3 * np.arange(6)  # 3 T and 1.5 T echo trains (s)


def signal(pd, te, b0, r2, field, sign=1):
    """Closed-form echoes [n_echo, ...]: (W + F sum_p a_p exp(i s 2 pi f_p TE)) exp(-R2* TE) exp(i s 2 pi field TE)."""
    f = PPM * GYRO_MHZ * b0
    sh = (len(te),) + (1,) * np.ndim(pd)
    fat = np.sum(
        (AMP / AMP.sum())[:, None] * np.exp(sign * 2j * np.pi * f[:, None] * te[None]), 0
    ).reshape(sh)
    return (
        ((1 - pd / 100) + (pd / 100) * fat)
        * np.exp(-r2 * te.reshape(sh))
        * np.exp(sign * 2j * np.pi * field * te.reshape(sh))
    )


def blocks():
    pd = np.zeros((16, 32))
    mask = np.zeros((16, 32), bool)
    for k, v in enumerate([0, 10, 25, 40, 60, 75, 90, 100]):
        sl = (slice(1 + 8 * (k // 4), 7 + 8 * (k // 4)), slice(1 + 8 * (k % 4), 7 + 8 * (k % 4)))
        pd[sl] = v
        mask[sl] = True
    return pd, mask


def test_noiseless_phantom():
    """The validation the package prescribes: analytic data without noise, parameters on round values."""
    pd, mask = blocks()
    worst = 0.0
    n = 0
    for b0, te in ((3.0, TE3), (1.5, TE15)):
        for r2, field in ((40.0, 0.0), (40.0, 50.0), (100.0, 0.0), (60.0, -25.0)):
            r, _ = caught(
                lambda: fit_fat_water(
                    signal(pd, te, b0, r2, field) * mask[None],
                    te,
                    PPM * GYRO_MHZ * b0,
                    AMP,
                    mask=mask,
                )
            )
            e = np.abs(r["pdff_uncorrected"] - pd)[mask]
            worst = max(worst, float(np.mean(e > 1)))
            n += 1
            assert np.mean(e > 1) == 0, (
                f"{100 * np.mean(e > 1):.1f} % of the voxels off by > 1 pp (worst {e.max():.0f} pp) at {b0} T, R2* {r2:g} 1/s, field {field:g} Hz, no noise"
            )
            assert (
                np.abs(r["r2s"] - r2)[mask].max() <= 0.5
                and np.abs(r["field_hz"] - field)[mask].max() <= 0.5
            )
    return f"{n} noiseless cases at 1.5 T and 3 T: PDFF within 1 pp, R2* within 0.5 1/s, field within 0.5 Hz in every voxel"


def test_field_across_half_alias_period():
    """One connected object, PDFF 10 to 50 % with a 90 % insert, field from -0.6 to +0.6 alias periods."""
    n = 48
    yy, xx = np.mgrid[0:n, 0:n] / n - 0.5
    obj = (xx / 0.44) ** 2 + (yy / 0.36) ** 2 < 1
    pd = np.clip(10 + 40 * (yy + 0.5), 0, 100)
    pd[(xx - 0.2) ** 2 + (yy + 0.1) ** 2 < 0.08**2] = 90.0
    pd = pd * obj
    out = []
    for b0, te in ((1.5, TE15), (3.0, TE3)):
        period = 1 / (te[1] - te[0])
        field = 0.6 * period * (2 * xx) / 0.88 + 0.06 * period * (2 * yy) ** 2
        for seed in (0, 1):
            rng = np.random.default_rng(seed)
            s = signal(pd, te, b0, 50.0, field) * obj[None]
            s = s + 0.003 * (rng.normal(size=s.shape) + 1j * rng.normal(size=s.shape))
            r = fit_fat_water(s, te, PPM * GYRO_MHZ * b0, AMP, mask=obj)
            bad = float(np.mean(np.abs(r["pdff_uncorrected"] - pd)[obj] > 5))
            fe = (r["field_hz"] - field)[obj]
            fe = (fe + period / 2) % period - period / 2
            assert bad < 0.005, (
                f"{100 * bad:.1f} % of the voxels off by > 5 pp at {b0} T with the field at {field[obj].min():.0f} to {field[obj].max():.0f} Hz (alias period {period:.0f} Hz)"
            )
            # field_hz is right modulo the period
            assert np.median(np.abs(fe)) < 2, np.median(np.abs(fe))
            assert np.abs(r["field_hz"][obj]).max() <= period / 2 + 5  # and comes back wrapped
        out.append(f"{b0} T +-{np.abs(field[obj]).max():.0f} Hz of {period:.0f}")
    return (
        "field beyond half the alias period ("
        + ", ".join(out)
        + "): no swapped region, field right modulo 1/dTE"
    )


def test_defaults_and_offsets():
    pd, mask = blocks()
    assert np.array_equal(
        fat_offsets_hz(3.0), fat_offsets_hz(3.0, FAT_PPM_REL_WATER)
    ) and np.allclose(fat_offsets_hz(3.0), PPM * GYRO_MHZ * 3.0, rtol=1e-12)
    # the frequency the scanner stores
    assert np.allclose(fat_offsets_hz(imaging_frequency_mhz=FREQ_MHZ), PPM * FREQ_MHZ, rtol=1e-12)
    assert np.array_equal(fat_offsets_hz(b0_T=1.5), fat_offsets_hz(1.5))  # alias used by qsm_lib
    assert (
        abs(fat_offsets_hz(3.0, [0.90, 1.30], reference_ppm=4.7)[1] - (1.30 - 4.7) * GYRO_MHZ * 3.0)
        < 1e-9
    )
    # MHz typed as tesla
    assert raises(lambda: fat_offsets_hz(FREQ_MHZ), "tesla", "imaging_frequency_mhz")
    assert raises(
        lambda: fat_offsets_hz(FREQ_MHZ / GYRO_MHZ, imaging_frequency_mhz=FREQ_MHZ), "exactly one"
    ) and raises(lambda: fat_offsets_hz(), "exactly one")
    # absolute shifts without the water shift
    _, w = caught(lambda: fat_offsets_hz(3.0, [0.90, 1.30, 2.10, 2.75, 4.20, 5.30]))
    assert any("reference_ppm" in x for x in w), w
    assert (
        caught(lambda: fat_offsets_hz(3.0, [0.90, 1.30, 2.10], reference_ppm=4.7))[1] == []
        and caught(lambda: fat_offsets_hz(3.0))[1] == []
    )
    rng = np.random.default_rng(0)
    s = signal(pd, TE3, 3.0, 45.0, 20.0) * mask[None]
    s = s + 0.002 * (rng.normal(size=s.shape) + 1j * rng.normal(size=s.shape)) * mask[None]
    # amplitudes default to FAT_AMPLITUDES
    r = fit_fat_water(s, TE3, fat_offsets_hz(3.0), mask=mask)
    e = np.abs(r["pdff_uncorrected"] - pd)[mask]
    assert e.max() < 3 and np.median(e) < 0.5, (e.max(), np.median(e))
    # three own peaks need their amplitudes
    assert raises(lambda: fit_fat_water(s, TE3, fat_offsets_hz(3.0)[:3], mask=mask), "amplitudes")
    return f"fat_offsets_hz(3.0) and fit_fat_water(signal, te_s, offsets) use the six-peak default (max PDFF error {e.max():.2f} pp); tesla, MHz and absolute ppm are told apart"


def test_layout_and_unit_errors():
    pd, mask = blocks()
    off = PPM * GYRO_MHZ * 3.0
    s = signal(pd, TE3, 3.0, 45.0, 20.0) * mask[None]
    # echo axis last
    assert raises(lambda: fit_fat_water(np.moveaxis(s, 0, -1), TE3, off, AMP), "n_echo", "FIRST")
    assert raises(lambda: fit_fat_water(s, TE3 * 1e3, off, AMP, mask=mask), "seconds")  # TE in ms
    assert raises(lambda: fit_fat_water(s, TE3, off, AMP, mask=mask[:, :8]), "mask")
    one, _ = caught(lambda: fit_fat_water(s[:, 9, 12], TE3, off, AMP))  # one curve [n_echo]
    assert (
        one["pdff_uncorrected"].shape == ()
        and abs(float(one["pdff_uncorrected"]) - pd[9, 12]) < 0.5
        and abs(float(one["r2s"]) - 45.0) <= 0.5
    )
    assert raises(lambda: fat_fraction(0.8, 0.2, 10.0, 0.010), "t1_fat_s")
    # TR and T1 both in ms: tr / t1 is the same
    v, w = caught(lambda: spgr_weight(10.0, 10.0, 1400.0))
    a = np.deg2rad(10.0)
    e = np.exp(-10.0 / 1400.0)
    assert (
        v == np.sin(a) * (1 - e) / (1 - np.cos(a) * e)
        and len(w) == 1
        and "seconds" in w[0]
        and "same unit" in w[0]
    ), (v, w)
    assert (
        abs(v - spgr_weight(10.0, 0.010, 1.4)) < 1e-12
        and caught(lambda: spgr_weight(10.0, 0.010, 1.4))[1] == []
    )
    _, w = caught(lambda: fat_fraction(0.8, 0.2, 10.0, 10.0, 1.2, 0.45))
    assert any("tr_s" in x for x in w), w  # TR in ms next to T1 in s
    return "echo axis last, TE in ms and a wrong mask raise a ValueError that names the layout or the unit; TR and T1 both in ms keep the weight and warn; one curve [n_echo] is fitted"


def test_fat_fraction():
    """Closed form: spoiled-GRE weights typed here; real inputs keep their signs, complex inputs warn."""
    flip, tr, t1w, t1f, b1 = 10.0, 0.010, 1.2, 0.45, 0.7
    a = np.deg2rad(flip) * b1
    sw = np.sin(a) * (1 - np.exp(-tr / t1w)) / (1 - np.cos(a) * np.exp(-tr / t1w))
    sf = np.sin(a) * (1 - np.exp(-tr / t1f)) / (1 - np.cos(a) * np.exp(-tr / t1f))
    pd = np.array([0.0, 20.0, 50.0, 100.0])
    W = (1 - pd / 100) * sw
    F = pd / 100 * sf
    v, w = caught(lambda: fat_fraction(W, F, flip, tr, t1w, t1f, b1))
    assert np.allclose(v, pd, atol=1e-9) and w == [], (v, w)
    assert np.allclose(fat_fraction(W, F), 100 * F / (W + F)) and np.allclose(
        spgr_weight(flip, tr, t1w, b1), sw, rtol=1e-12
    )
    ph = np.exp(0.4j)
    v, w = caught(lambda: fat_fraction(W * ph, F * ph, flip, tr, t1w, t1f, b1))
    assert np.allclose(v, pd, atol=1e-9) and any(
        "magnitude" in x and "water_real" in x for x in w
    ), w
    v, w = caught(lambda: fat_fraction(W, F, flip, 10.0, 1200.0, 450.0, b1))  # TR and both T1 in ms
    assert np.allclose(v, pd, atol=1e-9) and len(w) == 1 and "same unit" in w[0], (v, w)
    return "fat_fraction matches the closed form with and without the T1 correction; complex input warns about the magnitude fallback; TR and T1 all in ms give the same PDFF with one warning"


def test_residual_tells_the_sign():
    pd, mask = blocks()
    off = PPM * GYRO_MHZ * 3.0
    rng = np.random.default_rng(1)
    s = signal(pd, TE3, 3.0, 45.0, 20.0, sign=-1) * mask[None]
    s = s + 0.002 * (rng.normal(size=s.shape) + 1j * rng.normal(size=s.shape)) * mask[None]
    good = fit_fat_water(s, TE3, off, AMP, mask=mask, sign=-1)
    bad = fit_fat_water(s, TE3, off, AMP, mask=mask, sign=+1)
    mg, mb = np.median(good["residual"][mask]), np.median(bad["residual"][mask])
    assert mb > 5 * mg and mg < 0.02, (mg, mb)
    assert np.abs(good["pdff_uncorrected"] - pd)[mask].max() < 3 and np.all(
        good["residual"][~mask] == 0
    )
    return f"'residual' (root of residual energy over signal energy): median {mg:.4f} with the sign of the data, {mb:.4f} with the other one"


def test_r2s_grid_edge_flag():
    pd, mask = blocks()
    off = PPM * GYRO_MHZ * 3.0
    rng = np.random.default_rng(2)
    s = signal(pd, TE3, 3.0, 600.0, 20.0) * mask[None]
    s = s + 1e-4 * (rng.normal(size=s.shape) + 1j * rng.normal(size=s.shape)) * mask[None]
    # default grid ends at 400 1/s
    r, w = caught(lambda: fit_fat_water(s, TE3, off, AMP, mask=mask))
    assert (
        r["r2s_at_grid_edge"][mask].mean() > 0.9
        and not r["r2s_at_grid_edge"][~mask].any()
        and any("r2s_grid" in x for x in w)
    ), (r["r2s_at_grid_edge"][mask].mean(), w)
    r2, w2 = caught(
        lambda: fit_fat_water(s, TE3, off, AMP, mask=mask, r2s_grid=np.linspace(0, 1000, 51))
    )
    assert (
        not r2["r2s_at_grid_edge"].any()
        and w2 == []
        and np.abs(r2["r2s"] - 600.0)[mask].max() < 5
        and np.abs(r2["pdff_uncorrected"] - pd)[mask].max() < 2
    )
    return f"true R2* 600 1/s: default grid flags {100 * r['r2s_at_grid_edge'][mask].mean():.0f} % of the mask and warns; r2s_grid to 1000 returns R2* within {np.abs(r2['r2s'] - 600.0)[mask].max():.1f} 1/s"


if __name__ == "__main__":
    run_tests(
        [
            test_isolated_vials,
            test_noiseless_phantom,
            test_field_across_half_alias_period,
            test_defaults_and_offsets,
            test_layout_and_unit_errors,
            test_fat_fraction,
            test_residual_tells_the_sign,
            test_r2s_grid_edge_flag,
        ],
        "PASS all fatwater_lib tests passed",
    )
