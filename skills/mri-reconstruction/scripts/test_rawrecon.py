"""Tests for mrfoundry_rawrecon (python test_rawrecon.py). Every test prints PASS, FAIL or SKIPPED."""

import ast
import contextlib
import io
import os
import re
import subprocess
import sys
import tempfile
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mrfoundry_rawrecon as rr  # noqa: E402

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
    """(result, printed text, warning texts) of one call; a line that the helpers print once per process is
    printed again."""
    rr._SAID.clear()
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


def lattice(n, R, off, n_acs):
    """Sampled lines: every R-th line from off plus n_acs contiguous centre lines."""
    m = np.zeros(n, bool)
    m[off::R] = True
    m[n // 2 - n_acs // 2 : n // 2 - n_acs // 2 + n_acs] = True
    return m


def numpy_fft2c(a):
    """Centred orthonormal FFT over the last two axes with numpy alone (no code of the module)."""
    return np.fft.fftshift(
        np.fft.fft2(np.fft.ifftshift(a, axes=(-2, -1)), norm="ortho"), axes=(-2, -1)
    )


def numpy_ifft2c(a):
    """Inverse of numpy_fft2c."""
    return np.fft.fftshift(
        np.fft.ifft2(np.fft.ifftshift(a, axes=(-2, -1)), norm="ortho"), axes=(-2, -1)
    )


def magnitude_error(image, truth):
    """||image| - truth| / |truth| over the whole image, without a scale fit."""
    return float(np.linalg.norm(np.abs(image) - truth) / np.linalg.norm(truth))


# ---- object, coil maps and fully sampled k-space that the tests share ----
ny = nx = 64
y, x = np.mgrid[0:ny, 0:nx]
obj = ((x - 32) ** 2 / 24**2 + (y - 30) ** 2 / 20**2 < 1).astype(float)
obj += 0.6 * ((x - 22) ** 2 + (y - 26) ** 2 < 36) + 0.3 * ((x - 40) ** 2 + (y - 36) ** 2 < 49)
obj[10:14, 30:34] += 0.8  # asymmetric feature for orientation checks
phase = np.exp(1j * 0.6 * np.pi * ((x - 32) / 64 + 0.5 * (y - 32) / 64))
img = obj * phase
C = 8
ang = 2 * np.pi * np.arange(C) / C
sens = np.array(
    [
        np.exp(-(((x - 32 - 40 * np.cos(a)) ** 2 + (y - 32 - 40 * np.sin(a)) ** 2) / (2 * 30**2)))
        * np.exp(1j * a)
        for a in ang
    ]
)
sens /= np.sqrt(np.sum(np.abs(sens) ** 2, 0, keepdims=True))
coil = sens * img
ksp = rr.fft2c(coil)
full_rss = rr.rss(rr.ifft2c(ksp))
ref = np.abs(img)


def mag_err(v):
    """nrmse of |v| against |img| inside the object, without a scale fit."""
    return rr.nrmse(np.abs(img), np.abs(v), obj > 0, fit_scale=False)[0]


def t_fft_pair():
    assert np.allclose(rr.ifft2c(ksp), coil) and np.isclose(
        np.sum(np.abs(ksp) ** 2), np.sum(np.abs(coil) ** 2)
    )


check("centred orthonormal FFT pair: round trip and energy preserved", t_fft_pair)


def t_encoding_sign():
    obj_small = np.zeros((16, 16))
    obj_small[3:6, 9:13] = 1.0
    obj_small[11, 2] = 2.0
    for sgn in (-1, 1):
        s = rr.direct_dft_signed(obj_small, sgn)
        assert np.allclose(rr.image_from_kspace(s, sgn), obj_small, atol=1e-12)
    wrong = np.abs(rr.image_from_kspace(rr.direct_dft_signed(obj_small, 1), -1))
    assert np.allclose(wrong, np.roll(obj_small[::-1, ::-1], (1, 1), axis=(0, 1)), atol=1e-12)
    assert np.allclose(rr.direct_dft_signed(obj_small, -1), rr.fft2c(obj_small), atol=1e-12)


check(
    "encoding sign: image_from_kspace matches an explicit-sum forward model for both signs; the wrong sign mirrors and shifts by one pixel",
    t_encoding_sign,
)


def t_prewhiten():
    rs = np.random.default_rng(0)
    psi = np.cov(rs.normal(size=(C, 5000)) + 0.5 * rs.normal(size=(1, 5000)))
    Lc = np.linalg.cholesky(psi)
    noise = Lc @ ((rs.normal(size=(C, 200000)) + 1j * rs.normal(size=(C, 200000))) / np.sqrt(2))
    psi_hat = rr.noise_covariance(noise)
    assert np.allclose(rr.noise_covariance(rr.prewhiten(noise, psi_hat)), np.eye(C), atol=1e-10)


check("noise covariance estimate and prewhitening give identity covariance", t_prewhiten)


def t_oversampling_fov():
    wide = np.zeros((C, ny, 2 * nx), complex)
    wide[:, :, nx // 2 : nx // 2 + nx] = coil
    kw = rr.fft2c(wide)
    kr = rr.remove_readout_oversampling(kw, 2, axis=-1)
    assert kr.shape == ksp.shape
    assert np.allclose(rr.ifft2c(kr), coil, atol=1e-12) and np.allclose(kr, ksp, atol=1e-12)


check("readout oversampling removal recovers the nominal-FOV image", t_oversampling_fov)


def t_grappa():
    for Rf in (2, 3):
        mask = lattice(ny, Rf, 0, 24)
        acs_sl = slice(ny // 2 - 12, ny // 2 + 12)
        ku = ksp * mask[None, :, None]
        kg = rr.grappa_2d(ku, Rf, ksp[:, acs_sl, :])
        e, _ = rr.nrmse(rr.rss(rr.ifft2c(ksp)), rr.rss(rr.ifft2c(kg)), obj > 0)
        e0, _ = rr.nrmse(rr.rss(rr.ifft2c(ksp)), rr.rss(rr.ifft2c(ku)), obj > 0)
        assert e < 0.03 and e < e0 / 5, (Rf, e, e0)
        print("     R=%d with 24 ACS lines: NRMSE %.4f (zero-filled %.3f)" % (Rf, e, e0))


check("grappa_2d at R = 2 and 3: error under 0.03 and a fifth of the zero-filled error", t_grappa)

pf = np.zeros(ny, bool)
pf[ny // 2 - 12 :] = True  # asymmetric sampling: 12 lines before the centre, all lines after
kp = ksp * pf[None, :, None]


def t_pocs():
    ipocs = rr.pocs_partial_fourier(kp, pf, n_iter=40)
    ezf, _ = rr.nrmse(rr.rss(rr.ifft2c(ksp)), rr.rss(rr.ifft2c(kp)), obj > 0)
    epc, _ = rr.nrmse(rr.rss(rr.ifft2c(ksp)), rr.rss(ipocs), obj > 0)
    assert epc < 0.5 * ezf, (epc, ezf)
    print("     NRMSE %.4f vs zero-filled %.4f" % (epc, ezf))


check("POCS partial Fourier: under half of the zero-filled error", t_pocs)

m2 = lattice(ny, 2, 0, 16)
xs = rr.sense_cg(ksp * m2[None, :, None], m2, sens, n_iter=100)
zf2 = np.sum(sens.conj() * rr.ifft2c(ksp * m2[None, :, None]), 0)  # the same data, zero-filled


def t_sense_exact():
    e, a = rr.nrmse(img, xs, obj > 0, fit_scale=False)
    assert e < 1e-3, e
    print("     NRMSE %.1e" % e)


check("CG-SENSE (R=2 + 16 ACS) recovers the complex image without rescaling", t_sense_exact)


def t_replica_noise():
    full = np.ones(ny, bool)
    sd = rr.pseudo_replica(lambda k: rr.rss(rr.ifft2c(k)), 1000 * ksp, None, n_rep=200, seed=1)
    # unit-variance complex k-space noise -> magnitude noise std 1/sqrt(2) at high SNR (ortho FFT, sum|s|^2 = 1)
    assert abs(np.median(sd[obj > 0]) - 1 / np.sqrt(2)) < 0.05, np.median(sd[obj > 0])
    sd2 = rr.pseudo_replica(
        lambda k: np.abs(rr.sense_cg(k, m2, sens, n_iter=60)),
        1000 * ksp * m2[None, :, None],
        None,
        n_rep=60,
        seed=2,
        mask=np.repeat(m2[:, None], nx, 1)[None].repeat(C, 0),
    )
    sd1 = rr.pseudo_replica(
        lambda k: np.abs(rr.sense_cg(k, full, sens, n_iter=60)), 1000 * ksp, None, n_rep=60, seed=3
    )
    inside = obj > 0
    assert np.median(sd2[inside]) > np.median(sd1[inside])
    print("     median ratio %.2f" % (np.median(sd2[inside]) / np.median(sd1[inside])))


check("pseudo-replica noise: accelerated SENSE noisier than full sampling", t_replica_noise)


# ---- correlated complex coil noise; every draw from rng is made here, in this order ----
rng = np.random.default_rng(7)
Cc = 6
G = rng.normal(size=(Cc, Cc)) + 1j * rng.normal(size=(Cc, Cc))
psi_img = (G @ G.conj().T) / Cc + 0.5 * np.eye(Cc)  # complex, strongly correlated channels
sens6 = sens[:Cc] / np.sqrt(np.sum(np.abs(sens[:Cc]) ** 2, 0, keepdims=True))


def cnoise(cov, shape):
    """Complex noise [coil, *shape] with covariance cov, drawn from rng."""
    L = np.linalg.cholesky(cov)
    z = (
        rng.normal(size=(cov.shape[0],) + shape) + 1j * rng.normal(size=(cov.shape[0],) + shape)
    ) / np.sqrt(2)
    return np.tensordot(L, z, axes=(1, 0))


dwell_img, dwell_noise, navg, amp = 5e-6, 2.5e-6, 3, 40.0
psi_noise = psi_img * dwell_img / dwell_noise  # wider bandwidth -> more noise per sample
noise_scan = cnoise(psi_noise, (20000,))
kav = np.mean(
    [rr.fft2c(amp * sens6 * img) + cnoise(psi_img, (ny, nx)) for _ in range(navg)], axis=0
)
noise_only = np.mean([cnoise(psi_img, (ny, nx)) for _ in range(navg)], 0)
noisy_sets = [
    ksp + 0.002 * (rng.normal(size=ksp.shape) + 1j * rng.normal(size=ksp.shape)) for _ in range(4)
]
psi_est = rr.scale_noise_covariance(rr.noise_covariance(noise_scan), dwell_noise, dwell_img)


def t_noise_covariance():
    assert np.max(np.abs(psi_img.imag)) > 0.1
    assert np.linalg.norm(psi_est - psi_img) / np.linalg.norm(psi_img) < 0.05
    X = noise_scan.T  # samples as rows: the conjugation trap
    assert np.allclose(
        X.T @ X.conj() / X.shape[0],
        rr.noise_covariance(noise_scan),
        atol=1e-2 * np.abs(psi_noise).max(),
    )
    assert np.linalg.norm(X.conj().T @ X / X.shape[0] - psi_noise) / np.linalg.norm(psi_noise) > 0.2


check(
    "noise covariance: dwell scaling recovered; samples-as-rows conj(Psi) trap detected",
    t_noise_covariance,
)


def t_snr_units():
    snr = rr.snr_units_image(rr.ifft2c(kav), psi_est, n_averages=navg, sens=sens6)
    q = np.real(np.einsum("cyx,cd,dyx->yx", sens6.conj(), np.linalg.inv(psi_img), sens6))
    truth_snr = np.sqrt(2 * navg) * amp * np.abs(img) * np.sqrt(q)
    hi = truth_snr > 25
    assert abs(np.median(np.abs(snr[hi]) / truth_snr[hi]) - 1) < 0.03
    pure = rr.snr_units_image(rr.ifft2c(noise_only), psi_est, navg, sens6)
    assert abs(np.std(pure.real) - 1) < 0.05 and abs(np.std(pure.imag) - 1) < 0.05
    low = np.abs(pure) < np.percentile(np.abs(pure), 15)
    print(
        f"     median SNR ratio {np.median(np.abs(snr[hi]) / truth_snr[hi]):.3f}; pure-noise real SD {np.std(pure.real):.3f}"
        f" (SD in the lowest-15% magnitude pixels {np.std(pure.real[low]):.2f}: biased, never use it)"
    )


check(
    "snr_units_image: correlated noise, dwell scaling and averages give the closed-form SNR within 3 %; pure noise has SD 1 per component",
    t_snr_units,
)


def t_orientation():
    name, sh, cc, _ = rr.orientation_check(np.roll(ref[::-1, ::-1], (1, 1), (0, 1)), ref)
    assert name == "flip_xy" and sh == (1, 1) and cc > 0.999
    assert rr.orientation_check(ref, ref)[:2] == ("identity", (0, 0))
    assert rr.orientation_check(ref.T, ref)[0] == "transpose"


check(
    "orientation_check names the flip/transpose and shift that map a reconstruction onto the reference",
    t_orientation,
)


# ---- the reconstruction chosen by simulated error with realistic noise, not by data consistency ----
R3 = 3
acs3 = np.zeros(ny, bool)
acs3[ny // 2 - 10 : ny // 2 + 10] = True
m3 = lattice(ny, R3, 0, 20)


def t_rank_simulated():
    maps3 = rr.coil_maps_from_acs(ksp * m3[None, :, None], acs3)
    # close to the true maps
    assert np.median(np.abs(np.sum(maps3.conj() * sens, 0))[obj > 0]) > 0.95
    cands = {
        "grappa R3 (exact data consistency)": lambda k: rr.rss(
            rr.ifft2c(rr.grappa_2d(k, R3, k[:, acs3, :]))
        ),
        "cg-sense lam=0": lambda k: np.abs(rr.sense_cg(k, m3, maps3, lamda=0.0, n_iter=60)),
        "cg-sense lam=0.05": lambda k: np.abs(rr.sense_cg(k, m3, maps3, lamda=0.05, n_iter=60)),
    }
    ranked = rr.rank_reconstructions(
        cands, obj, sens, m3, n_rep=2, region=obj > 0, noise_scale=0.08
    )
    # noise amplification ranks last
    assert ranked[-1][1] == "cg-sense lam=0" and ranked[0][1] == "cg-sense lam=0.05"
    print("     " + "; ".join(f"{n} NRMSE {e:.3f}" for e, n in ranked))


check(
    "rank_reconstructions (R=3, noisy simulation): the regularized CG-SENSE ranks first, the unregularized one last",
    t_rank_simulated,
)


# ---- sampling pattern read from the mask, GRAPPA from the mask, phase-preserving combination ----
def t_pattern_from_mask():
    cases = ((3, 1, 6), (2, 1, 8), (4, 2, 11), (3, 0, 12))
    for (Rf, off, half), noisy in zip(cases, noisy_sets):
        mask = lattice(ny, Rf, off, 2 * half + 1)
        pat = rr.sampling_pattern(mask)
        # the contiguous run may include lattice lines adjacent to the calibration block
        lo, hi = pat["acs"]
        assert (
            pat["R"] == Rf
            and pat["offset"] == off % Rf
            and pat["regular"]
            and ny // 2 - half - 1 <= lo <= ny // 2 - half
            and ny // 2 + half <= hi <= ny // 2 + half + 1
        ), (Rf, pat)
        kg, _ = rr.grappa_from_mask(noisy * mask[None, :, None], mask)
        e, _ = rr.nrmse(rr.rss(rr.ifft2c(ksp)), rr.rss(rr.ifft2c(kg)), obj > 0)
        assert e < 0.06, (Rf, off, e)
        print("     R=%d offset=%d ACS %s; grappa_from_mask NRMSE %.4f" % (Rf, off, pat["acs"], e))


check(
    "sampling_pattern reads R, offset and the calibration block from the mask; grappa_from_mask error under 0.06",
    t_pattern_from_mask,
)


def t_wrong_R():
    # a hand-derived estimate (1/spacing of the first acquired lines) returns 2 for any R >= 3
    mask = lattice(ny, 4, 1, 23)
    bad_R = max(2, int(round(1.0 / np.median(np.diff(np.flatnonzero(mask)[:8])))))
    assert bad_R == 2 and rr.sampling_pattern(mask)["R"] == 4
    kb = rr.grappa_2d(ksp * mask[None, :, None], bad_R, ksp[:, ny // 2 - 11 : ny // 2 + 12, :])
    eb, _ = rr.nrmse(rr.rss(rr.ifft2c(ksp)), rr.rss(rr.ifft2c(kb)), obj > 0)
    eg, _ = rr.nrmse(
        rr.rss(rr.ifft2c(ksp)),
        rr.rss(rr.ifft2c(rr.grappa_from_mask(ksp * mask[None, :, None], mask)[0])),
        obj > 0,
    )
    assert eg < 0.03 and eb > 2 * eg, (eg, eb)
    print("     NRMSE %.3f vs %.4f with sampling_pattern" % (eb, eg))


check(
    "a wrong R from a hand-derived pattern: more than twice the error of the pattern read by sampling_pattern",
    t_wrong_R,
)


def t_sense_combine():
    assert np.allclose(rr.sense_combine(coil, sens), img, atol=1e-10)


check("sense_combine returns the complex image (linear in the data)", t_sense_combine)


def t_rank_endpoint():
    # a biased-scale candidate ties on NRMSE (scale fitted) and loses on the ROI mean
    cand2 = {
        "exact": lambda k: rr.rss(rr.ifft2c(k)),
        "scaled": lambda k: 0.8 * rr.rss(rr.ifft2c(k)),
    }
    mfull = np.ones(ny, bool)

    def roi_err(rec, tr):
        return abs(np.mean(np.abs(rec)[obj > 0]) / np.mean(np.abs(tr)[obj > 0]) - 1)

    r_img = rr.rank_reconstructions(
        cand2, rr.rss(coil), sens, mfull, n_rep=1, region=obj > 0, noise_scale=0.0
    )
    r_end = rr.rank_reconstructions(
        cand2, rr.rss(coil), sens, mfull, n_rep=1, noise_scale=0.0, metric=roi_err
    )
    assert (
        abs(r_img[0][0] - r_img[1][0]) < 1e-9 and r_end[0][1] == "exact" and r_end[1][0] > 0.15
    ), (r_img, r_end)
    print("     ROI mean error %.2f for a scaled candidate" % r_end[1][0])


check("rank_reconstructions(metric=...) ranks by the endpoint, not by the image", t_rank_endpoint)


# ---- result check, mask handling, replica SD, default iterations, layout guards ----
def t_shift():
    name, shift, cc, _ = rr.orientation_check(np.roll(ref, (ny // 2, nx // 2), (0, 1)), ref)
    assert (
        name == "identity" and tuple(abs(s) for s in shift) == (ny // 2, nx // 2) and cc > 0.99
    ), (name, shift, round(cc, 3))


check(
    "orientation_check names a half-field-of-view shift (missing fftshift) as a shift, not as a flip",
    t_shift,
)


def t_transpose():
    o2 = ref[:, 8:56]
    assert rr.orientation_check(o2.T, o2)[:2] == ("transpose", (0, 0))


check("orientation_check answers transpose for a transposed non-square image", t_transpose)


def t_recon_check():
    good = said(rr.recon_check, xs, img, obj > 0, reference=zf2)[0]
    assert (
        good["ok"]
        and good["orientation"] == "identity"
        and good["nrmse"] < 1e-3 < good["nrmse_reference"]
    ), good
    assert all(l.startswith(("PASS", "FAIL", "NOT CHECKED")) for l in good["lines"]) and any(
        l.startswith("PASS error") for l in good["lines"]
    )
    # error equal to the reference: WARN, neither PASS nor FAIL
    same = said(rr.recon_check, zf2, img, obj > 0, reference=zf2)[0]
    assert (
        same["ok"]
        and any(l.startswith("WARN error") for l in same["lines"])
        and not any(l.startswith(("PASS error", "FAIL error")) for l in same["lines"])
    ), same["lines"]
    # fully sampled data: the zero-filled image is the right one
    exact = said(rr.recon_check, np.abs(img), img, obj > 0, reference=img)[0]
    assert exact["ok"] and any(l.startswith("WARN error") for l in exact["lines"]), exact["lines"]
    # four-fold aliasing without calibration lines: error above the reference
    alias4 = rr.rss(rr.ifft2c(ksp * lattice(ny, 4, 0, 0)[None, :, None]))
    worse = said(rr.recon_check, alias4, img, obj > 0, reference=zf2)[0]
    assert not worse["ok"] and any(l.startswith("FAIL error") for l in worse["lines"]), worse[
        "lines"
    ]
    assert said(rr.recon_check, alias4, img, obj > 0)[0]["nrmse"] > 0.4
    # mis-scaled: error without scale fit is 0.5
    half = said(rr.recon_check, 0.5 * np.abs(img), img, obj > 0, reference=zf2)[0]
    assert abs(half["scale"] - 2) < 0.01 and not half["ok"], half["lines"]
    assert not said(rr.recon_check, 0.5 * np.abs(img), img, obj > 0, scale_tol=0.05)[0]["ok"]
    flip = said(rr.recon_check, np.abs(img)[::-1], img)[0]
    assert flip["orientation"] == "flip_y" and not flip["ok"]
    assert (
        said(rr.recon_check, xs, img, obj > 0, min_corr=0.99)[0]["ok"]
        and not said(rr.recon_check, zf2, img, obj > 0, min_corr=0.99)[0]["ok"]
    )
    sym = (
        ((x - 30) ** 2 + (y - 32) ** 2 < 150) + 0.5 * ((x - 20) ** 2 + (y - 22) ** 2 < 16)
    ).astype(float)  # its transpose, shifted by (2, -2), is itself
    twin = said(rr.recon_check, sym, sym)[0]
    assert (
        twin["ok"]
        and twin["orientation"] == "identity"
        and twin["shift"] == (0, 0)
        and any(l.startswith("WARN orientation") for l in twin["lines"])
    ), twin["lines"]


check(
    "recon_check: error below the reference PASS, equal WARN, above FAIL; a mis-scaled and a flipped image fail",
    t_recon_check,
)


def t_recon_check_cli():
    with tempfile.TemporaryDirectory() as d:
        for name, a in (
            ("good", xs),
            ("truth", img),
            ("zf", zf2),
            ("region", obj > 0),
            ("half", 0.5 * np.abs(img)),
        ):
            np.save(os.path.join(d, name + ".npy"), a)
        cmd = [sys.executable, "-B", os.path.join(HERE, "mrfoundry_rawrecon.py"), "--recon-check"]
        tail = [
            os.path.join(d, "truth.npy"),
            "--reference",
            os.path.join(d, "zf.npy"),
            "--region",
            os.path.join(d, "region.npy"),
        ]
        ok = subprocess.run(
            cmd + [os.path.join(d, "good.npy")] + tail, capture_output=True, text=True
        )
        bad = subprocess.run(
            cmd + [os.path.join(d, "half.npy")] + tail, capture_output=True, text=True
        )
        same = subprocess.run(
            cmd + [os.path.join(d, "zf.npy")] + tail, capture_output=True, text=True
        )
        gone = subprocess.run(
            cmd + [os.path.join(d, "none.npy")] + tail, capture_output=True, text=True
        )
    assert ok.returncode == 0 and "PASS orientation" in ok.stdout and "PASS error" in ok.stdout, (
        ok.returncode,
        ok.stdout[-200:],
        ok.stderr[-200:],
    )
    assert bad.returncode == 1 and "FAIL error" in bad.stdout, (bad.returncode, bad.stdout[-200:])
    assert (
        same.returncode == 0 and "WARN error" in same.stdout and "PASS error" not in same.stdout
    ), (same.returncode, same.stdout[-200:])
    assert gone.returncode == 1 and gone.stdout.startswith("FAIL"), (
        gone.returncode,
        gone.stdout[-200:],
    )


check(
    "--recon-check command: exit 0 with PASS lines for a correct image, exit 0 with a WARN line for the reference itself, exit 1 with a FAIL line for a worse image or a missing file",
    t_recon_check_cli,
)


def t_irregular():
    rs = np.random.default_rng(5)
    m = np.zeros(ny, bool)
    m[28:36] = True
    m |= rs.random(ny) < 0.2
    pat = rr.sampling_pattern(m)
    assert pat["regular"] is False and pat["n_missing"] > 0, pat
    assert "missing" in raises(rr.grappa_from_mask, ksp * m[None, :, None], m)
    m = lattice(ny, 3, 1, 16)
    m[10] = False
    pat = rr.sampling_pattern(m)
    assert pat["regular"] is False and pat["n_missing"] == 1 and "line 10" in pat["irregularity"], (
        pat
    )
    assert "line 10" in raises(rr.grappa_from_mask, ksp * m[None, :, None], m)


check(
    "sampling_pattern: a random mask and a lattice with a hole are not regular; grappa_from_mask raises and names the missing line",
    t_irregular,
)


def t_extra_line():
    m = lattice(ny, 3, 1, 16)
    kg0 = rr.grappa_from_mask(ksp * m[None, :, None], m)[0]
    m[12] = True
    kg, pat = rr.grappa_from_mask(ksp * m[None, :, None], m)
    assert (
        pat["regular"] is False
        and pat["n_missing"] == 0
        and "off the lattice" in pat["irregularity"]
    ), pat
    rest = np.arange(ny) != 12
    assert np.array_equal(kg[:, rest], kg0[:, rest]) and np.array_equal(kg[:, 12], ksp[:, 12])


check(
    "an acquired line off the lattice is kept and reported (regular False), the other lines are filled as without it",
    t_extra_line,
)


def t_not_filled():
    m = lattice(ny, 4, 1, 24)
    w = said(rr.grappa_2d, ksp * m[None, :, None], 2, ksp[:, 20:44])[2]
    assert any("not filled" in x for x in w), w
    assert not said(rr.grappa_2d, ksp * m[None, :, None], 4, ksp[:, 20:44])[2]


check(
    "grappa_2d warns when a wrong R leaves lines empty, and is silent for the right R", t_not_filled
)


def t_kx():
    mk = lattice(nx, 3, 1, 16)
    kx_data = ksp * mk[None, None, :]
    for mask in (np.repeat(mk[None, :], ny, 0), mk):
        assert "swapaxes" in raises(rr.grappa_from_mask, kx_data, mask), mask.shape
    kg = rr.grappa_from_mask(kx_data.swapaxes(-1, -2), mk)[0].swapaxes(-1, -2)
    assert rr.nrmse(full_rss, rr.rss(rr.ifft2c(kg)), obj > 0)[0] < 0.03


check(
    "data or mask undersampled along kx: grappa_from_mask raises with the swapaxes call, which then works",
    t_kx,
)


def t_centre_square():
    noisy = noisy_sets[-1]
    m2d = np.zeros((ny, nx), bool)
    m2d[::2] = True
    m2d[20:44, 20:44] = True
    kg, pat = rr.grappa_from_mask(noisy * m2d[None], m2d)
    kl = rr.grappa_from_mask(noisy * m2d.any(axis=1)[None, :, None], m2d.any(axis=1))[0]
    e_sq = rr.nrmse(full_rss, rr.rss(rr.ifft2c(kg)), obj > 0)[0]
    e_line = rr.nrmse(full_rss, rr.rss(rr.ifft2c(kl)), obj > 0)[0]
    assert pat["R"] == 2 and e_sq < 1.5 * e_line and np.array_equal(kg[:, m2d], noisy[:, m2d]), (
        pat,
        e_sq,
        e_line,
    )
    k24 = rr.grappa_2d(
        noisy * m2d.any(axis=1)[None, :, None] * ~(np.arange(ny) % 2 > 0)[None, :, None],
        2,
        noisy[:, 20:44, 20:44],
    )
    # calibration data given apart from the scan
    assert rr.nrmse(full_rss, rr.rss(rr.ifft2c(k24)), obj > 0)[0] < 0.03


check(
    "centre-square calibration: a [ky, kx] mask is filled within 1.5x of the error with full calibration lines; grappa_2d takes a narrow acs",
    t_centre_square,
)


def t_layout():
    assert "[coil, ky, kx]" in raises(
        rr.grappa_from_mask, np.moveaxis(ksp, 0, -1), lattice(ny, 2, 0, 16)
    )
    assert "[coil, ky, kx]" in raises(rr.sense_cg, np.moveaxis(ksp, 0, -1), m2, sens, n_iter=5)
    assert "[coil, ky, kx]" in raises(rr.grappa_2d, np.moveaxis(ksp, 0, -1), 2, ksp[:, 20:44])
    assert "coil" in raises(rr.noise_covariance, np.zeros((200, 8), complex))
    assert "do not match" in raises(rr.sense_cg, ksp, m2, sens[:4], n_iter=5)
    assert any("real-valued" in x for x in said(rr.sense_cg, np.abs(ksp), m2, sens, n_iter=2)[2])
    assert np.allclose(
        rr.pocs_partial_fourier(kp, np.repeat(pf[:, None], nx, 1), n_iter=5),
        rr.pocs_partial_fourier(kp, pf, n_iter=5),
    )


check(
    "layout errors name the expected layout: coil-last k-space, [samples, coil] noise, maps of another coil count; 2-D mask for POCS",
    t_layout,
)


def t_check_layout():
    cols = slice(29, 35)
    m = lattice(ny, 2, 0, 16)
    # [8 coils, 64 ky, 6 kx]: fewer kx samples than coils and lines
    blk = (ksp * m[None, :, None])[:, :, cols]
    acs_blk = ksp[:, 24:40, cols]
    for call in (
        lambda **k: rr.grappa_2d(blk, 2, acs_blk, **k),
        lambda **k: rr.grappa_from_mask(blk, m, **k),
        lambda **k: rr.sense_cg(blk, m, sens[:, :, cols], n_iter=5, **k),
    ):
        assert "check_layout=False" in raises(call)
    wide = np.zeros((C, ny, 16), complex)
    wide[:, :, 5:11] = blk  # the same data padded along kx pass the guard
    assert np.allclose(
        rr.grappa_2d(blk, 2, acs_blk, check_layout=False),
        rr.grappa_2d(wide, 2, acs_blk)[:, :, 5:11],
        rtol=1e-12,
        atol=1e-14,
    )
    kg, pat = rr.grappa_from_mask(blk, m, check_layout=False)
    assert pat["R"] == 2 and np.allclose(
        kg,
        rr.grappa_2d(wide, 2, blk[:, pat["acs"][0] : pat["acs"][1] + 1], offset=pat["offset"])[
            :, :, 5:11
        ],
        rtol=1e-12,
        atol=1e-14,
    )
    xb = rr.sense_cg(blk, m, sens[:, :, cols], n_iter=5, check_layout=False)
    assert xb.shape == (ny, 6) and np.all(np.isfinite(xb)) and np.any(xb)


check(
    "a [coil, ky, kx] block with fewer kx samples than coils and lines raises with the way through, and check_layout=False computes it",
    t_check_layout,
)


def t_echoes():
    # as many echoes as coils: no shape error to help
    ech = np.array([img * np.exp(0.3j * e - 0.1 * e) for e in range(C)])
    x4 = sens[:, None] * ech[None]
    out = rr.sense_combine(x4, sens)
    assert out.shape == ech.shape and np.allclose(out, ech, atol=1e-9), "relative error %.2f" % (
        np.linalg.norm(out - ech) / np.linalg.norm(ech)
    )
    s4 = rr.snr_units_image(x4, np.eye(C), 1, sens)
    assert np.allclose(
        s4, np.array([rr.snr_units_image(x4[:, e], np.eye(C), 1, sens) for e in range(C)])
    )
    assert "coil axis first" in raises(rr.sense_combine, np.moveaxis(x4[:, :5], 0, 1), sens)


check(
    "sense_combine and snr_units_image take [coil, echo, y, x] with one map set and refuse [echo, coil, y, x]",
    t_echoes,
)


def t_component():
    def rec(q):
        return rr.sense_combine(rr.ifft2c(q), sens)

    def mag(q):
        return np.abs(rec(q))

    sd = rr.pseudo_replica(rec, 100 * ksp, None, n_rep=200, seed=1, per_component=True)
    # unit complex variance: 0.707 per component
    assert abs(np.median(sd[obj > 0]) * np.sqrt(2) - 1) < 0.05, np.median(sd[obj > 0])
    # default: both components together
    assert (
        abs(np.median(rr.pseudo_replica(rec, 100 * ksp, None, n_rep=200, seed=1)[obj > 0]) - 1)
        < 0.05
    )
    assert np.array_equal(
        rr.pseudo_replica(mag, 100 * ksp, None, n_rep=20, seed=1, per_component=True),
        rr.pseudo_replica(mag, 100 * ksp, None, n_rep=20, seed=1),
    )


check(
    "pseudo_replica(per_component=True) is the SD of one real component of a complex reconstruction (0.707 for unit complex noise)",
    t_component,
)


def t_ky_mask():
    def rec(q):
        return np.abs(rr.sense_cg(q, m2, sens, n_iter=20))

    k2 = 100 * ksp * m2[None, :, None]
    a = rr.pseudo_replica(rec, k2, None, n_rep=30, seed=2, mask=m2)
    b = rr.pseudo_replica(rec, k2, None, n_rep=30, seed=2, mask=np.repeat(m2[:, None], nx, 1))
    assert np.allclose(a, b), "ratio of medians %.2f" % (np.median(a) / np.median(b))


check("pseudo_replica reads a [ky] mask as sense_cg does", t_ky_mask)

rs11 = np.random.default_rng(11)
yn3 = (
    ksp + 0.08 * (rs11.normal(size=ksp.shape) + 1j * rs11.normal(size=ksp.shape)) / np.sqrt(2)
) * m3[None, :, None]


def t_default_noisy():
    xd, txt, _ = said(rr.sense_cg, yn3, m3, sens)
    errs = [mag_err(rr.sense_cg(yn3, m3, sens, n_iter=i)) for i in range(1, 31)]
    assert mag_err(xd) <= 1.15 * min(errs), (
        "default %.4f, best n_iter %d: %.4f, n_iter 30: %.4f"
        % (mag_err(xd), int(np.argmin(errs)) + 1, min(errs), errs[-1])
    )
    n = int(txt.split("iterate ")[1].split(" of")[0])
    assert np.array_equal(xd, rr.sense_cg(yn3, m3, sens, n_iter=n))
    print(
        "     R = 3, 8 coils, noise 0.08: default error %.4f at iterate %d (best n_iter %d: %.4f; n_iter=50: %.4f)"
        % (
            mag_err(xd),
            n,
            int(np.argmin(errs)) + 1,
            min(errs),
            mag_err(rr.sense_cg(yn3, m3, sens, n_iter=50)),
        )
    )


check(
    "sense_cg without lamda and n_iter: error within 1.15x of the best n_iter in 1..30, and the printed n_iter repeats it exactly",
    t_default_noisy,
)


def t_series_rule():
    line = said(rr.sense_cg, yn3, m3, sens)[1]
    rule = (
        r"iterate (\d+) of \d+ .*\(pass n_iter=\1 to repeat it; images fitted together, such as echoes, "
        r"take ONE n_iter for all, the median of their printed iterates rounded down, not a stop each; "
    )
    assert re.search(rule, line), line[:300]


check(
    "sense_cg without lamda and n_iter: the printed line names the iterate and says that images fitted together take one "
    "n_iter, the median of their printed iterates rounded down",
    t_series_rule,
)


def t_default_exact():
    k2 = ksp * m2[None, :, None]
    assert np.array_equal(
        said(rr.sense_cg, k2, m2, sens)[0], rr.sense_cg(k2, m2, sens, lamda=0.0, n_iter=50)
    )
    _, printed, warned = said(rr.sense_cg, yn3, m3, sens, n_iter=5)
    assert printed == "" and any("before convergence" in x for x in warned)
    assert not said(rr.sense_cg, k2, m2, sens, n_iter=100)[2]


check(
    "sense_cg: noise-free data give the 50-iteration result; a stated n_iter prints nothing and warns only when it ends the loop",
    t_default_exact,
)


def t_padded():
    pad = 32
    yy_p = (np.arange(ny + 2 * pad)[:, None] + 0.5) * ny / (ny + 2 * pad) - 0.5 + 0 * x[:1]
    xx_p = x[:1] + 0 * yy_p
    s_p = np.array(
        [
            np.exp(
                -(
                    ((xx_p - 32 - 40 * np.cos(a)) ** 2 + (yy_p - 32 - 40 * np.sin(a)) ** 2)
                    / (2 * 30**2)
                )
            )
            * np.exp(1j * a)
            for a in ang
        ]
    )
    s_p /= np.sqrt(np.sum(np.abs(s_p) ** 2, 0, keepdims=True))
    kpad = np.zeros((ny + 2 * pad, nx), complex)
    kpad[pad : pad + ny] = rr.fft2c(img)
    # the object on the finer grid, same voxel values
    i_p = rr.ifft2c(kpad) * np.sqrt((ny + 2 * pad) / ny)
    m_p = np.zeros(ny + 2 * pad, bool)
    m_p[pad : pad + ny] = m3
    rs = np.random.default_rng(12)
    k_p = rr.fft2c(s_p * i_p)
    y_p = (
        k_p + 0.08 * (rs.normal(size=k_p.shape) + 1j * rs.normal(size=k_p.shape)) / np.sqrt(2)
    ) * m_p[None, :, None]
    x_p, _, w = said(rr.sense_cg, y_p, m_p, s_p)
    reg = np.abs(i_p) > 0.5
    e_p = rr.nrmse(np.abs(i_p), np.abs(x_p), reg, fit_scale=False)[0]
    e64 = mag_err(said(rr.sense_cg, yn3, m3, sens)[0])
    e_full = rr.nrmse(
        np.abs(i_p), np.abs(rr.sense_cg(y_p, m_p, s_p, n_iter=50)), reg, fit_scale=False
    )[0]
    assert e_p <= 1.2 * e64, "padded %.4f, unpadded %.4f, padded with n_iter=50: %.4f" % (
        e_p,
        e64,
        e_full,
    )
    assert any("never sampled" in t for t in w), w
    print(
        "     %d of %d stored ky lines never sampled: default error %.4f (unpadded matrix %.4f; n_iter=50 on the padded matrix %.4f)"
        % (2 * pad, ny + 2 * pad, e_p, e64, e_full)
    )


check(
    "sense_cg default on a matrix zero-padded to twice the lines along ky: error within 1.2x of the unpadded case, and a warning names the band",
    t_padded,
)


def t_zero():
    z = rr.sense_cg(np.zeros_like(ksp), np.ones(ny, bool), sens)
    assert z.shape == (ny, nx) and not np.any(z)
    assert not np.any(rr.sense_cg(np.zeros_like(ksp), np.ones(ny, bool), sens, n_iter=10))


check("sense_cg on all-zero data returns zeros, not NaN", t_zero)


def t_oversampling():
    small = np.zeros((6, 15), complex)
    small[2, 3] = 1
    small[3, 7] = 3
    small[4, 11] = 2j
    wide15 = np.zeros((6, 30), complex)
    wide15[:, 15 - 7 : 15 - 7 + 15] = small
    assert (
        np.abs(rr.ifft2c(rr.remove_readout_oversampling(rr.fft2c(wide15), 2)) - small).max() < 1e-9
    )
    assert rr.remove_readout_oversampling(rr.fft2c(wide15), 2.0).shape == (6, 15)


check(
    "remove_readout_oversampling keeps the centre for an odd nominal size and takes a float factor",
    t_oversampling,
)


def t_regions():
    lab = np.zeros((ny, nx), int)
    lab[10:14, 30:34] = 1
    lab[(x - 22) ** 2 + (y - 26) ** 2 < 16] = 2
    c2 = {
        "lam %g" % l: (lambda q, l=l: np.abs(rr.sense_cg(q, m3, sens, lamda=l, n_iter=40)))
        for l in (0.02, 0.3)
    }
    out, _, w = said(
        rr.rank_reconstructions,
        c2,
        img,
        sens,
        m3,
        n_rep=3,
        region=obj > 0,
        noise_scale=0.08,
        regions=lab,
    )
    strong, mild = out
    assert strong["name"] == "lam 0.3" and strong["error"] < mild["error"]  # wins on voxel error
    assert strong["scale"] > 1.2 and abs(mild["scale"] - 1) < 0.05, (strong["scale"], mild["scale"])
    assert all(
        strong["region_bias"][i] < -0.15 and abs(mild["region_bias"][i]) < 0.05 for i in (1, 2)
    ), (strong["region_bias"], mild["region_bias"])
    assert all(
        abs(strong["region_bias"][i]) > 5 * strong["region_sd"][i] for i in (1, 2)
    )  # the bias, not the noise, decides a region mean
    assert any("fitted scale" in v and "lam 0.3" in v for v in w), w
    plain = rr.rank_reconstructions(c2, img, sens, m3, n_rep=3, region=obj > 0, noise_scale=0.08)
    assert [(o["error"], o["name"]) for o in out] == plain
    print(
        "     lamda 0.3 wins on NRMSE (%.3f against %.3f) with fitted scale %.2f and region-mean bias %+.0f %% (lamda 0.02: %+.1f %%)"
        % (
            strong["error"],
            mild["error"],
            strong["scale"],
            100 * strong["region_bias"][1],
            100 * mild["region_bias"][1],
        )
    )


check(
    "rank_reconstructions(regions=...): the candidate that wins on voxel error shows its region-mean bias, and a warning names its fitted scale",
    t_regions,
)


def t_match():
    c3 = {
        "lam %g" % l: (lambda q, l=l: np.abs(rr.sense_cg(q, m3, sens, lamda=l, n_iter=40)))
        for l in (0.0, 0.03, 0.3)
    }
    runs = [
        rr.rank_reconstructions(
            c3, sc * obj, sens, m3, n_rep=2, region=obj > 0, noise_scale=0.08, match=yn3
        )
        for sc in (1, 100, 1e4)
    ]
    assert all([n for _, n in r] == [n for _, n in runs[0]] for r in runs) and np.allclose(
        [e for e, _ in runs[2]], [e for e, _ in runs[0]], rtol=1e-6
    ), runs
    # without match the units of truth pick the winner
    unmatched = rr.rank_reconstructions(
        c3, 100 * obj, sens, m3, n_rep=2, region=obj > 0, noise_scale=0.08
    )
    assert unmatched[0][1] != runs[0][0][1]


check("rank_reconstructions(match=ksp): the ranking does not depend on the units of truth", t_match)


# ---- default stop of sense_cg on data with what measured data have; noise-equivalent bandwidth ----
def measured_like(
    R, n_acs, band, sigma, pattern="lattice", seed=0, C=8, unequal=False, ny=96, nx=64
):
    """(ksp, mask [ky, kx], calibration mask, truth [y, x], noise variance per coil) of a simulated acquisition: an
    object with phase, edges, thin lines, dots and a texture; C coil maps that are not normalized; complex coil
    noise (E|n|^2 = sigma^2, or between 0.5 and 1.5 sigma^2 per coil); band stored ky lines at each edge never
    sampled; a lattice or random lines plus n_acs centre lines. Forward model: numpy FFT of the coil images on a
    grid twice as fine, of which the centre of k-space is kept (no code of the module). truth: root sum of
    squares of the noise-free coil images of all lines of the sampled extent."""
    rs = np.random.default_rng(100 + seed)
    Y, X = np.mgrid[0 : 2 * ny, 0 : 2 * nx]
    v = (Y + 0.5) / (2 * ny) - 0.5
    u = (X + 0.5) / (2 * nx) - 0.5

    def ell(cy, cx, ry, rx):
        """Inside of the ellipse with centre (cy, cx) and half axes (ry, rx)."""
        return ((u - cx) / rx) ** 2 + ((v - cy) / ry) ** 2 < 1

    o = (
        0.9 * ell(0.02, -0.01, 0.36, 0.33)
        - 0.25 * ell(0.03, -0.01, 0.31, 0.28)
        + 0.3 * ell(-0.10, 0.08, 0.10, 0.14)
        - 0.35 * ell(0.14, -0.10, 0.07, 0.11)
    )
    for j in range(6):
        o = (
            o
            + 0.35 * ((np.abs(v + 0.20 - 0.03 * j) < 0.006) & (np.abs(u - 0.05) < 0.12))
            + 0.4 * ell(0.2 - 0.07 * j, -0.2 + 0.06 * j, 0.012, 0.012)
        )
    o = np.clip(
        o + 0.12 * ell(0.0, -0.14, 0.09, 0.07) * np.sin(2 * np.pi * (25 * u + 17 * v)), 0, None
    ) * ell(0.02, -0.01, 0.36, 0.33)
    o = o * np.exp(
        1j
        * (
            2.2 * u
            + 1.4 * v
            - 3 * u * v
            + 5 * u**2
            + 0.9 * np.exp(-((u - 0.1) ** 2 + (v + 0.05) ** 2) / 0.005)
        )
    )
    s = np.array(
        [
            (1 + ((u - 0.80 * np.cos(a)) ** 2 + (v - 0.86 * np.sin(a)) ** 2) / 0.13) ** -1.5
            * np.exp(1j * (a + 2 * (u * np.sin(a) - v * np.cos(a))))
            for a in 2 * np.pi * (np.arange(C) + 0.3) / C
        ]
    )
    kf = numpy_fft2c(s * o)
    # stored matrix, same voxel values
    k = kf[:, ny - ny // 2 : ny - ny // 2 + ny, nx - nx // 2 : nx - nx // 2 + nx] / 2
    ext = np.zeros((ny, nx), bool)
    ext[band : ny - band] = True
    var = sigma**2 * (np.linspace(0.5, 1.5, C)[rs.permutation(C)] if unequal else np.ones(C))
    noise = np.sqrt(var / 2)[:, None, None] * (
        rs.normal(size=k.shape) + 1j * rs.normal(size=k.shape)
    )
    lines = np.zeros(ny, bool)
    cal = np.zeros(ny, bool)
    cal[ny // 2 - n_acs // 2 : ny // 2 - n_acs // 2 + n_acs] = True
    if pattern == "lattice":
        lines[band : ny - band : R] = True
    else:
        lines[
            rs.choice(
                np.flatnonzero(ext.any(1) & ~cal),
                max((ny - 2 * band) // R - n_acs, 1),
                replace=False,
            )
        ] = True
    m = (lines | cal)[:, None] & ext
    truth = np.sqrt(np.sum(np.abs(numpy_ifft2c(k * ext)) ** 2, 0))
    return (k + noise) * m, m, cal[:, None] & ext, truth, var


FITTED = [
    dict(R=2, n_acs=16, band=8, sigma=0.003),
    dict(R=3, n_acs=16, band=8, sigma=0.02),
    dict(R=4, n_acs=12, band=12, sigma=0.003),
    dict(R=4, n_acs=24, band=0, sigma=0.05),
    dict(R=4, n_acs=16, band=8, sigma=0.05, pattern="random", seed=1),
    dict(R=3, n_acs=12, band=8, sigma=0.03, unequal=True, C=16, seed=3),
    dict(R=5, n_acs=16, band=8, sigma=0.0035, pattern="random", unequal=True, C=6, seed=3),
    dict(R=5, n_acs=12, band=8, sigma=0.03, pattern="random", unequal=True, C=16, seed=3),
]


def fitted_case(kw, stated=False):
    """One case: errors of the default call (with the true noise variance when stated), of the best of the listed
    iteration counts, of 50 iterations and of zero filling (magnitude against the noise-free truth over the whole
    image, no scale fit); printed line; variance."""
    k, m, cal, truth, var = measured_like(**kw)
    maps = rr.coil_maps_from_acs(k, cal)
    e = {
        i: magnitude_error(rr.sense_cg(k, m, maps, n_iter=i), truth)
        for i in (1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30, 50)
    }
    xd, txt, _ = said(rr.sense_cg, k, m, maps, **({"noise_var": var} if stated else {}))
    return (
        magnitude_error(xd, truth),
        min(e.values()),
        min(e, key=e.get),
        e[50],
        magnitude_error(rr.sense_combine(rr.ifft2c(k), maps), truth),
        txt,
        var,
    )


def t_default_fitted():
    bad = []
    worst = 0
    for kw in FITTED:
        ed, eb, kb, e50, ezf, txt, var = fitted_case(kw)
        why = [
            w
            for w, c in (
                ("above 1.2 x the best iterate", ed > 1.2 * eb),
                ("not below zero filling", eb < ezf <= ed),
                ("not below 50 iterations", eb < e50 <= ed),
            )
            if c
        ]
        if why:
            bad.append(
                "R=%d %s, %d centre lines, band %d, noise %g%s: %s: default %.3f%s, best %.3f (n_iter=%d), zero-filled %.3f, n_iter=50 %.3f"
                % (
                    kw["R"],
                    kw.get("pattern", "lattice"),
                    kw["n_acs"],
                    kw["band"],
                    kw["sigma"],
                    " unequal" if kw.get("unequal") else "",
                    " and ".join(why),
                    ed,
                    " (iterate %s)" % txt.split("iterate ")[1].split(" ")[0]
                    if "iterate " in txt
                    else "",
                    eb,
                    kb,
                    ezf,
                    e50,
                )
            )
        worst = max(worst, ed / eb)
    assert not bad, "%d of %d cases: " % (len(bad), len(FITTED)) + "; ".join(bad)
    print(
        "     %d cases (R 2 to 5, lattice and random lines, 12 to 24 centre lines, noise 0.003 to 0.05, band 0 to 12 lines, equal and unequal coil noise): worst default error %.3f x the best iterate"
        % (len(FITTED), worst)
    )


check(
    "sense_cg default with maps fitted to the centre lines, object phase, fine structure, coil noise and an unsampled band: below zero filling and 50 iterations wherever the best iterate is, and within 1.2x of the best iterate",
    t_default_fitted,
)


def t_noise_var():
    kw = dict(R=3, n_acs=16, band=8, sigma=0.05)
    ed, eb, kb, e50, ezf, txt, var = fitted_case(kw)
    assert "noise variance: " in txt, "the default call names no noise variance: %r" % txt[:60]
    read = float(txt.split("noise variance: ")[1].split(" ")[0]) / np.median(var)
    # fitted maps do not inflate it at this noise
    assert 0.8 < read < 1.2, "variance of the outermost ring / true noise variance: %.2f" % read
    es, _, _, _, _, txt_s, _ = fitted_case(kw, stated=True)
    assert "noise variance as stated: 0.0025 " in txt_s and es <= 1.2 * eb, (txt_s, es, eb)
    k, m, cal, truth, var = measured_like(**kw)
    maps = rr.coil_maps_from_acs(k, cal)
    assert np.array_equal(
        said(rr.sense_cg, k, m, maps, noise_var=var)[0],
        said(rr.sense_cg, k, m, maps, noise_var=float(var[0]))[0],
    )  # equal variances: one value or one per coil
    assert said(rr.sense_cg, k, m, maps, n_iter=3, noise_var=var)[1] == "" and np.array_equal(
        rr.sense_cg(k, m, maps, n_iter=3, noise_var=var), rr.sense_cg(k, m, maps, n_iter=3)
    )
    for bad in (np.eye(len(var)), var[:3], 0.0, -1.0, float("nan")):
        assert "noise_var" in raises(rr.sense_cg, k, m, maps, noise_var=bad)
    print(
        "     R = 3, noise 0.05, maps from 16 lines: variance of the outermost ring / true noise variance %.2f"
        % read
    )


check(
    "sense_cg(noise_var=...): the variance taken from the outermost ring is within 20 % of the true one with fitted maps and is named; a stated variance (one value or one per coil) is used and named; a matrix, a wrong length or a non-positive value raise",
    t_noise_var,
)


def t_noise_bandwidth():
    rs = np.random.default_rng(21)
    Cn, L, n = 4, 300, 192
    w = (rs.normal(size=(Cn, L, n)) + 1j * rs.normal(size=(Cn, L, n))) / np.sqrt(2)
    # digital filter with |H|^2 = cos^4(pi k / n), k from the band centre
    f = (np.roll(w, 1, -1) + 2 * w + np.roll(w, -1, -1)) / 4
    h2 = np.cos(np.pi * (np.arange(n) - n // 2) / n) ** 4
    assert abs(h2.mean() - 0.375) < 1e-12  # mean over the band: 3/8
    for pb, lo, hi in ((0.5, n // 4, 3 * n // 4), (0.25, 3 * n // 8, 5 * n // 8)):
        exact = h2.mean() / h2[lo:hi].mean()  # 0.5409 for the central half
        r, sp, se = rr.noise_bandwidth(f, pb)
        assert abs(r - exact) < 4 * se and se < 0.01 * exact, (pb, r, exact, se)
        assert (
            sp.shape == (n,)
            and abs(sp.mean() - 1) < 1e-9
            and np.abs(sp - h2 / h2.mean()).max() < 0.3
        ), np.abs(sp - h2 / h2.mean()).max()
    assert abs(rr.noise_bandwidth(f, 0.5)[0] - 0.5409) < 0.002
    # one-sided filter: |H|^2 = (1 - sin(2 pi k / n)) / 2 at column n//2 + k of ifft2c images
    g = (w + 1j * np.roll(w, 1, -1)) / 2
    sp_g = rr.noise_bandwidth(g, 0.5)[1]
    one_sided = 1 - np.sin(2 * np.pi * (np.arange(n) - n // 2) / n)
    assert np.abs(sp_g - one_sided).max() < 0.3 and np.abs(sp_g - one_sided[::-1]).max() > 1, (
        np.abs(sp_g - one_sided).max(),
        np.abs(sp_g - one_sided[::-1]).max(),
    )
    r_w, sp_w, se_w = rr.noise_bandwidth(w, 0.5)
    assert abs(r_w - 1) < 4 * se_w and se_w < 0.01, (r_w, se_w)  # white noise: 1
    assert (
        abs(
            rr.noise_bandwidth(np.moveaxis(f, -1, 1), 0.5, axis=1)[0]
            - rr.noise_bandwidth(f, 0.5)[0]
        )
        < 1e-12
    )
    assert np.isnan(rr.noise_bandwidth(f[:, 0], 0.5)[2])  # one readout: no standard error
    for bad in (0, 1.5):
        assert "passband" in raises(rr.noise_bandwidth, f, bad)
    assert "readout" in raises(rr.noise_bandwidth, f[0, 0], 0.5)
    print(
        "     filter (1, 2, 1) / 4: ratio %.4f +- %.4f for the central half (closed form %.4f); white noise %.4f +- %.4f"
        % (
            rr.noise_bandwidth(f, 0.5)[0],
            rr.noise_bandwidth(f, 0.5)[2],
            h2.mean() / h2[n // 4 : 3 * n // 4].mean(),
            r_w,
            se_w,
        )
    )


check(
    "noise_bandwidth: white noise through a known digital filter gives the closed-form ratio and spectrum, a one-sided filter the spectrum at the image columns of ifft2c; white noise gives 1",
    t_noise_bandwidth,
)


def t_bandwidth_scaling():
    rs = np.random.default_rng(22)
    Cn, L, n = 4, 400, 128

    def filtered_noise(sd):
        """White complex noise of standard deviation sd through the filter (1, 2, 1) / 4."""
        q = sd * (rs.normal(size=(Cn, L, n)) + 1j * rs.normal(size=(Cn, L, n))) / np.sqrt(2)
        return (np.roll(q, 1, -1) + 2 * q + np.roll(q, -1, -1)) / 4

    d_noise, d_img = 2.0e-6, 5.0e-6  # noise scan at 2.5 times the imaging bandwidth
    scan = filtered_noise(1.0)
    imaging = filtered_noise(np.sqrt(d_noise / d_img))  # same filter shape and white noise density
    psi_n = rr.noise_covariance(scan)
    r = rr.noise_bandwidth(scan, 0.5)[0]
    kept = rr.remove_readout_oversampling(imaging, 2)  # the image keeps the central half

    def level(psi):
        """Variance of the kept samples prewhitened with psi: 1 when psi is their covariance."""
        return float(np.mean(np.abs(rr.prewhiten(kept, psi)) ** 2))

    plain = level(rr.scale_noise_covariance(psi_n, d_noise, d_img))
    fixed = level(rr.scale_noise_covariance(psi_n, d_noise, d_img, noise_bandwidth_ratio=r))
    assert abs(fixed - 1) < 0.02 and abs(plain - 1 / r) < 0.03 and plain > 1.5, (plain, fixed, r)
    raw = float(
        np.mean(
            np.abs(
                rr.prewhiten(
                    imaging,
                    rr.scale_noise_covariance(
                        psi_n, d_noise, d_img, noise_bandwidth_ratio=r, imaging_bandwidth_ratio=r
                    ),
                )
            )
            ** 2
        )
    )
    assert abs(raw - 1) < 0.02, raw  # both ratios: covariance of the raw imaging samples
    assert np.array_equal(
        rr.scale_noise_covariance(psi_n, d_noise, d_img), np.asarray(psi_n) * (d_noise / d_img)
    )  # default: the dwell ratio alone
    print(
        "     noise variance of the kept half of the readout after prewhitening: %.3f with the dwell ratio alone, %.3f with noise_bandwidth_ratio=%.3f"
        % (plain, fixed, r)
    )


check(
    "scale_noise_covariance(noise_bandwidth_ratio=...): prewhitened noise of the kept readout band has variance 1; the dwell ratio alone leaves 1/ratio and is the default",
    t_bandwidth_scaling,
)


def t_maps_background():
    told = []
    for kw in (
        dict(R=2, n_acs=24, band=10, sigma=0.0),
        dict(R=4, n_acs=12, band=10, sigma=0.0, pattern="random", seed=2),
    ):
        k, m, cal, truth, var = measured_like(**kw)
        maps = rr.coil_maps_from_acs(k, cal)
        what = "noise-free data, R=%d %s lines, %d centre lines: " % (
            kw["R"],
            kw.get("pattern", "lattice"),
            kw["n_acs"],
        )
        zf = rr.sense_combine(rr.ifft2c(k), maps)
        r = np.sqrt(np.sum(np.abs(numpy_ifft2c(k)) ** 2, 0))  # root sum of squares of the same data
        e_zf, e_rss = magnitude_error(zf, truth), magnitude_error(r, truth)
        assert np.all(np.isfinite(zf)) and e_zf <= e_rss, (
            what
            + "error of the zero-filled sense_combine %.4g, of the root sum of squares of the same data %.4g; its largest magnitude is %.4g times the largest of the truth"
            % (e_zf, e_rss, np.abs(zf).max() / truth.max())
        )
        # |s^H x| <= |x| when sum |s|^2 is 1 or 0
        assert np.all(np.abs(zf) <= r * (1 + 1e-9)), (
            what
            + "sense_combine above the root sum of squares at %d voxels"
            % int(np.sum(np.abs(zf) > r * (1 + 1e-9)))
        )
        ss = np.sum(np.abs(maps) ** 2, 0)
        off = ss == 0
        assert np.all(off | (np.abs(ss - 1) < 1e-9)), (
            what
            + "sum |s|^2 is neither 0 nor 1 at %d voxels"
            % int(np.sum(~off & (np.abs(ss - 1) >= 1e-9)))
        )
        assert off.any() and not off[truth > 0.1 * truth.max()].any(), (
            int(off.sum()),
            int(off[truth > 0.1 * truth.max()].sum()),
        )
        C = k.shape[0]
        # Hermitian, positive definite
        psi = np.diag(np.linspace(0.5, 1.5, C)) + 0.1j * (np.eye(C, k=1) - np.eye(C, k=-1))
        for name, q in (
            ("sense_combine with psi", rr.sense_combine(rr.ifft2c(k), maps, psi)),
            ("snr_units_image with sens", rr.snr_units_image(rr.ifft2c(k), psi, sens=maps)),
            ("sense_cg, n_iter=5", rr.sense_cg(k, m, maps, n_iter=5)),
            ("sense_cg, default", said(rr.sense_cg, k, m, maps)[0]),
        ):
            assert np.all(np.isfinite(q)) and not np.any(q[off]), (
                what + name + " is not 0 where the maps are 0"
            )
        wide = np.sum(np.abs(rr.coil_maps_from_acs(k, cal, eps=0.02)) ** 2, 0)
        assert (
            np.all((wide == 0) | (np.abs(wide - 1) < 1e-9))
            and not np.any(wide[off])
            and (wide == 0).sum() > off.sum()
        )
        assert np.allclose(
            np.sum(np.abs(rr.coil_maps_from_acs(k, cal, eps=0)) ** 2, 0), 1, atol=1e-9, rtol=0
        )  # eps=0: norm 1 at every voxel
        told.append(
            "%d of %d voxels, zero-filled sense_combine error %.3f (root sum of squares %.3f)"
            % (off.sum(), off.size, e_zf, e_rss)
        )
    k, m, cal, truth, var = measured_like(R=3, n_acs=16, band=8, sigma=0.05)
    assert np.allclose(
        np.sum(np.abs(rr.coil_maps_from_acs(k, cal)) ** 2, 0), 1, atol=1e-9, rtol=0
    )  # with noise at this level no voxel is under the floor
    empty, _, warned = said(rr.coil_maps_from_acs, np.zeros_like(k), cal)
    assert not np.any(empty) and not warned, (
        "all-zero data: %d voxels are not 0 (nan: %s); warnings %s"
        % (int(np.any(empty != 0, 0).sum()), bool(np.isnan(empty).any()), warned[:1])
    )
    print("     maps are 0 at " + "; ".join(told))


check(
    "coil_maps_from_acs on noise-free data: maps are 0 where the calibration image is under the floor and normalized elsewhere; the zero-filled sense_combine is finite, nowhere above the root sum of squares and its error is not above it; sense_combine, snr_units_image and sense_cg return 0 there; all-zero data give zero maps",
    t_maps_background,
)


def t_kspace_input():
    n1, n2, nc, ne = 48, 30, 5, 3
    V, U = np.mgrid[0:n1, 0:n2]
    v = (V + 0.5) / n1 - 0.5
    u = (U + 0.5) / n2 - 0.5
    o = (
        ((u + 0.04) ** 2 / 0.31**2 + (v - 0.03) ** 2 / 0.37**2 < 1)
        * (1 + 0.5 * (u > 0.1))
        * np.exp(1j * (3.1 * u - 0.9 * v))
    )
    s = np.array(
        [
            np.exp(-((u - 0.9 * np.cos(a)) ** 2 + (v - 0.9 * np.sin(a)) ** 2) / 0.9)
            * np.exp(1j * a)
            for a in 2 * np.pi * (np.arange(nc) + 0.2) / nc
        ]
    )
    s = s / np.sqrt(np.sum(np.abs(s) ** 2, 0))
    rs = np.random.default_rng(21)
    # 3 echoes, 5 coils: no accidental match of the two axes
    ech = np.array([o * np.exp(-0.25 * e + 0.4j * e) for e in range(ne)])
    x4 = s[:, None] * ech[None] + 0.01 * (
        rs.normal(size=(nc, ne, n1, n2)) + 1j * rs.normal(size=(nc, ne, n1, n2))
    )
    k4 = numpy_fft2c(x4)

    def share(q):
        """Share of the energy in the central eighth of each of the last two axes."""
        centre = q[..., n1 // 2 - 3 : n1 // 2 + 3, n2 // 2 - 1 : n2 // 2 + 2]
        return float(np.sum(np.abs(centre) ** 2) / np.sum(np.abs(q) ** 2))

    def plain(q):
        """Combination with the conjugate maps (sum |s|^2 = 1), written out."""
        return np.sum(np.conj(s)[:, None] * q, 0)

    for what, fn, c in (
        ("sense_combine", lambda q: rr.sense_combine(q, s), 1.0),
        ("snr_units_image", lambda q: rr.snr_units_image(q, np.eye(nc), 1, s), np.sqrt(2.0)),
    ):
        out, _, w = said(fn, x4)
        assert out.shape == (ne, n1, n2) and not w, (
            what
            + ", images [coil, echo, y, x]: shape %s, warnings %s"
            % (out.shape, [t[:80] for t in w])
        )
        assert np.linalg.norm(out - c * ech) < 0.1 * np.linalg.norm(c * ech), (
            what
            + ", images: error against the object %.3f"
            % (np.linalg.norm(out - c * ech) / np.linalg.norm(c * ech))
        )
        outk, _, wk = said(fn, k4)
        assert len(wk) == 1 and "k-space" in wk[0] and "ifft2c" in wk[0], (
            what
            + ", k-space [coil, echo, ky, kx] passed as images: %d warnings %s"
            % (len(wk), [t[:80] for t in wk])
        )
        assert np.allclose(outk, c * plain(k4), rtol=1e-10, atol=1e-12), (
            what + ": the warning changed the values"
        )
        assert not said(fn, x4[:, 0])[2] and len(said(fn, k4[:, 0])[2]) == 1, (
            what + ": [coil, y, x] images warned, or k-space in that layout did not"
        )
    # after the named transform: no warning, the image result
    back, _, w = said(rr.sense_combine, rr.ifft2c(k4), s)
    assert not w and np.allclose(back, rr.sense_combine(x4, s), atol=1e-10)
    # noise alone is the same in both domains: never flagged
    nz = rs.normal(size=(nc, n1, n2)) + 1j * rs.normal(size=(nc, n1, n2))
    assert (
        not said(rr.sense_combine, nz, s)[2] and not said(rr.sense_combine, numpy_fft2c(nz), s)[2]
    )
    assert not said(rr.sense_combine, np.zeros_like(x4), s)[2]
    # the documented false alarm: a point-like object at the image centre
    dot = np.zeros((n1, n2))
    dot[n1 // 2, n2 // 2] = 1.0
    assert len(said(rr.sense_combine, s * dot, s)[2]) == 1
    print(
        "     share of the energy in the central eighth of each image axis: images %.3f, their k-space %.3f"
        % (share(x4), share(k4))
    )


check(
    "sense_combine and snr_units_image given k-space in place of images ([coil, echo, y, x] and [coil, y, x]): one warning that names ifft2c, values unchanged; none for images, for noise alone or after ifft2c; a point-like object at the image centre is flagged",
    t_kspace_input,
)


def t_api():
    path = os.path.join(HERE, "mrfoundry_rawrecon.py")
    names = [
        n.name
        for n in ast.parse(open(path).read()).body
        if isinstance(n, ast.FunctionDef) and not n.name.startswith("_")
    ]

    def api(*a):
        return subprocess.run(
            [sys.executable, "-B", path, "--api"] + list(a), capture_output=True, text=True
        ).stdout

    out = api()
    assert (
        "[coil, ky, kx]" in out
        and "k = 0" in out
        and "ONE real component" in out
        and len(out) <= 10000
    ), len(out)
    for n in names:
        blk = out.split("\n" + n + "(")[1].split("\n")[1:]
        first = [
            l
            for l in blk[: [i for i, l in enumerate(blk) if not l.startswith("    ")][0]]
            if "[more:" not in l
        ]
        assert "->" in " ".join(first) and first[-1].rstrip().endswith((".", ")")), (n, first)
    assert "fit_scale" in api("nrmse") and "[not described" not in api(*names)


check(
    "--api: conventions in the module text, every function with a first sentence that states what it returns, every parameter described",
    t_api,
)

if _failed:
    print("%d test(s) FAILED" % len(_failed))
    sys.exit(1)
print("all raw-data reconstruction tests passed")
