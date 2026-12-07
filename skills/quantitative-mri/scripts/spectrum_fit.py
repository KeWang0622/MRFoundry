"""MRFoundry helpers for ADC, signal-fraction and diffusivity-spectrum fits of diffusion MRI (numpy + scipy).

Conventions: signals are magnitudes with the b-value axis LAST; b and D are in reciprocal units (b in s/mm^2 with
D in mm^2/s, or b in ms/um^2 with D in um^2/ms). sigma and noise_sigma are the SD of ONE real noise component of the
combined image (root-sum-of-squares: of one channel, channels with equal uncorrelated noise) in ONE voxel, also when
the signals are averaged: an averaged curve is the root of the mean POWER and keeps this sigma. n_channels is 1 for
one complex channel or a phase-preserving combination (Rician magnitude) and the number of channels for
root-sum-of-squares, as in qmri_fit.fit_monoexp: E[M^2] = A^2 + 2 n_channels sigma^2.

Fits of exp(-b D) mixtures are ill-conditioned. Calibrate fixed settings on development data
(calibrate_basis), check identifiability, and use stratified recovery tests before trusting fractions.
"""

if (
    __name__ == "__main__" and "--api" in __import__("sys").argv
):  # signatures and docstrings; works without numpy
    import ast as _ast
    import sys as _sys

    _t = _ast.parse(open(__file__).read())
    _want = [a for a in _sys.argv[_sys.argv.index("--api") + 1 :] if not a.startswith("-")]
    _pub = [
        n
        for n in _t.body
        if isinstance(n, (_ast.FunctionDef, _ast.ClassDef)) and not n.name.startswith("_")
    ]
    _bad = [w for w in _want if w not in [n.name for n in _pub]]
    if _bad:
        import difflib as _dl

        print(
            f"not a public function of {__file__.split('/')[-1]}: {_bad}; close: "
            + ", ".join(_dl.get_close_matches(_bad[0], [n.name for n in _pub], 5, 0.4))
        )
        _sys.exit(1)
    if not _want:
        print((_ast.get_docstring(_t) or "").strip() + chr(10))
    for _n in _pub:
        if _want and _n.name not in _want:
            continue
        _f = (
            _n
            if isinstance(_n, _ast.FunctionDef)
            else next(
                (m for m in _n.body if isinstance(m, _ast.FunctionDef) and m.name == "__init__"),
                None,
            )
        )
        _a = _ast.unparse(_f.args).replace("self, ", "").replace("self", "") if _f else ""
        _d = (_ast.get_docstring(_n) or "").strip().splitlines()
        _k = (
            len(_d)
            if _want
            else next(
                (i + 1 for i, l in enumerate(_d[:4]) if l.rstrip().endswith((".", ")"))),
                min(len(_d), 1),
            )
        )
        _p = (
            [
                x.arg
                for x in (_f.args.posonlyargs + _f.args.args + _f.args.kwonlyargs)
                if x.arg != "self"
            ]
            if _f
            else []
        )
        _u = [
            q
            for q in _p
            if not __import__("re").search(
                r"(?<![A-Za-z0-9_])" + q + r"(?![A-Za-z0-9_])", " ".join(_d)
            )
        ]
        print(
            f"{_n.name}({_a})"
            + "".join(chr(10) + "    " + l for l in _d[:_k])
            + ((chr(10) + "    [more: --api " + _n.name + "]") if _k < len(_d) else "")
            + ((chr(10) + "    [not described: " + ", ".join(_u) + "]") if _want and _u else "")
        )
    _sys.exit(0)

import math
import warnings

import numpy as np
from scipy.optimize import nnls


def background_sigma(magnitude, background_mask, n_channels=1):
    """Noise SD of one real component from signal-free magnitude background; returns a float (sigma).
    magnitude: image or series of any shape; background_mask: boolean array of that shape, True in air without
    signal, ghosts or scanner masking. n_channels=1 (one complex channel or a phase-preserving combination):
    Rayleigh mean / sqrt(pi/2). n_channels=L (root-sum-of-squares of L channels with equal, uncorrelated noise):
    chi mean, sigma sqrt(2) Gamma(L + 1/2) / Gamma(L) (Constantinides et al., Magn Reson Med 1997;38:852).
    Pass the result as sigma or noise_sigma together with the same n_channels."""
    v = np.asarray(magnitude)[np.asarray(background_mask, bool)]
    if n_channels == 1:
        return float(v.mean() / np.sqrt(np.pi / 2))
    L = float(n_channels)
    return float(v.mean() / (math.sqrt(2.0) * math.exp(math.lgamma(L + 0.5) - math.lgamma(L))))


def _floor_corrected(magnitude, sigma, n_channels):
    """(sqrt(max(M^2 - 2 n_channels sigma^2, 0)), number of non-zero samples that were set to 0); no warning."""
    m = np.asarray(magnitude, float)
    out = np.sqrt(np.clip(m**2 - 2 * n_channels * sigma**2, 0, None))
    return out, int(np.count_nonzero((out == 0) & (m != 0)))


def floor_correct(magnitude, sigma, n_channels=1, averaged=None):
    """Noise-floor correction sqrt(max(M^2 - 2 n_channels sigma^2, 0)) for AVERAGED power, not for single voxels
    before a log fit; returns an array of the shape of magnitude.
    magnitude: M, any shape. sigma: SD of one real noise component of ONE voxel (background_sigma), never divided by
    the root of the number averaged: averaging does not lower the floor 2 n_channels sigma^2. n_channels: 1, or the
    number of channels of a root-sum-of-squares image. averaged: state what magnitude is.
    averaged=True: each sample is the root of a mean power over a region or over repeats,
    floor_correct(np.sqrt(np.mean(M ** 2, axis=0)), sigma, n_channels, averaged=True). E[M^2] = A^2 + 2 n_channels
    sigma^2 holds exactly, so the result is unbiased. Silent, unless non-zero samples are set to 0 (one warning
    with their number: an averaged signal under the floor holds no signal at that b-value).
    averaged=False: single voxels. One warning with the cost: a log fit of the result (adc_fit, fit_tensor_lls) is
    too high, also in voxels where no sample became 0 (those with a 0 return NaN). ADC error in the mean (median),
    one channel, D 1e-3 mm^2/s, b 0/250/500/750/1000 s/mm^2, signal at the highest b of 5 sigma | 2 sigma: no
    correction 0.0 (-1.2) | -2.2 (-7.7) %; corrected per voxel +3.9 (+2.3) | +7.5 (+0.9) % with 0.008 | 26 % of
    the voxels NaN; adc_fit with noise_sigma +0.7 (+0.3) | +6.3 (+1.8) %; power of regions of 100 voxels, then
    corrected, 0.0 (0.0) | +0.2 (+0.2) %. For a voxelwise ADC pass the uncorrected magnitudes to
    adc_fit(signals, bvals, noise_sigma=sigma, n_channels=n_channels).
    averaged=None (not stated): one warning per call that asks for it. Each warning holds the number of non-zero
    samples set to 0 when there is one (samples that are 0 on input, such as masked background, are not counted).
    ValueError for any other value of averaged."""
    if not (averaged is None or isinstance(averaged, (bool, np.bool_))):
        raise ValueError(
            f"floor_correct: averaged must be True (root of a mean power over a region or repeats), False (single "
            f"voxels) or None (not stated), got {averaged!r}"
        )
    out, n_set = _floor_corrected(magnitude, sigma, n_channels)
    under = f"{n_set} of {out.size} samples lie under the noise floor (M^2 < 2 n_channels sigma^2) and are set to 0"
    if averaged is None:
        warnings.warn(
            "floor_correct: averaged is not stated. The result is unbiased only for averaged power, "
            "floor_correct(np.sqrt(np.mean(M ** 2, axis=0)), sigma, n_channels, averaged=True); state averaged=True for "
            "such input or averaged=False for single voxels" + (f". {under}." if n_set else "."),
            stacklevel=2,
        )
    elif not averaged:
        warnings.warn(
            "floor_correct: averaged=False (single voxels): a log fit of the result is too high, mean ADC +3.9 % with "
            "5 sigma at the highest b and +7.5 % with 2 sigma, where the uncorrected fit has 0.0 % and -2.2 % (one "
            "channel, D 1e-3 mm^2/s, b 0 to 1000 s/mm^2)"
            + (f". {under}" if n_set else "")
            + ". For a voxelwise ADC pass "
            "the uncorrected magnitudes to adc_fit(signals, bvals, noise_sigma=sigma, n_channels=n_channels), or average "
            "the power over a region or repeats first and state averaged=True.",
            stacklevel=2,
        )
    elif n_set:
        warnings.warn(
            f"floor_correct: {under}: an averaged signal under the floor holds no signal at that b-value (sigma is the "
            f"SD of one real noise component of ONE voxel).",
            stacklevel=2,
        )
    return out


def _check_reciprocal_units(b, D, who):
    """Raise when b and D cannot be in reciprocal units: every basis term decayed below exp(-50) at the highest b,
    or no term decaying by more than 5 % over the whole b range."""
    if b.size == 0 or D.size == 0:
        return
    hi, lo = float(b.max() * D.min()), float(b.max() * D.max())
    if hi > 50 or lo < 0.05:
        raise ValueError(
            f"{who}: b and diffusivities must be in reciprocal units (b in s/mm^2 with D in mm^2/s, or b in ms/um^2 "
            f"with D in um^2/ms); got max(b) * min(D) = {hi:.3g} and max(b) * max(D) = {lo:.3g}, outside the "
            f"accepted range (max(b) * min(D) <= 50 and max(b) * max(D) >= 0.05)."
        )


def _over_lowest_b(Y, b):
    """Curves Y (n, n_b) divided by their mean over the samples at the lowest b-value."""
    b0 = Y[:, b < 1e-6 + b.min()].mean(1, keepdims=True)
    return Y / np.clip(b0, 1e-12, None)


def fit_weights(signals, bvals, diffusivities, lam=0.0, smooth=False, normalize_b0=True):
    """Nonnegative weights of signals ~ sum_j w_j exp(-b D_j) by NNLS; returns w (n_voxels, n_basis).
    signals: (n_voxels, n_b) or one curve (n_b,); bvals: (n_b,); diffusivities: (n_basis,) in the reciprocal unit
    of bvals (ValueError when max(b) * min(D) > 50 or max(b) * max(D) < 0.05: a unit mismatch).
    lam > 0 adds Tikhonov (smooth=False) or second-difference (smooth=True) regularization.
    normalize_b0=True divides each curve by its mean at the lowest b-value first; the weights then sum to about 1
    only when that b-value is 0. For fractions use fit_fixed_basis, which normalizes the weights."""
    b = np.asarray(bvals, float)
    D = np.asarray(diffusivities, float)
    Y = np.atleast_2d(np.asarray(signals, float))
    if Y.ndim != 2 or Y.shape[1] != b.size:
        raise ValueError(
            f"fit_weights: signals must be (n_voxels, n_b) with the b-value axis last and n_b = {b.size}; got {Y.shape}"
        )
    _check_reciprocal_units(b, D, "fit_weights")
    if normalize_b0:
        Y = _over_lowest_b(Y, b)
    A = np.exp(-np.outer(b, D))
    R = np.diff(np.eye(len(D)), 2, axis=0) if smooth else np.eye(len(D))
    if lam > 0:
        A = np.vstack([A, np.sqrt(lam) * R])
    pad = np.zeros(R.shape[0]) if lam > 0 else np.zeros(0)
    return np.array([nnls(A, np.concatenate([y, pad]))[0] for y in Y])


def fraction_below(weights, diffusivities, cutoff):
    """Fraction of the total weight in basis components with D < cutoff; returns (n_voxels,).
    weights: (n_voxels, n_basis) from fit_weights or fit_fixed_basis; diffusivities: (n_basis,) and cutoff in the
    same unit."""
    w = np.asarray(weights)
    D = np.asarray(diffusivities)
    return w[:, D < cutoff].sum(1) / np.clip(w.sum(1), 1e-12, None)


def _rician(rng, S, sigma):
    """Magnitude of S plus complex Gaussian noise of SD sigma per real component (the real part is drawn first)."""
    return np.abs(S + rng.normal(0, sigma, S.shape) + 1j * rng.normal(0, sigma, S.shape))


def _correlation(est, truth):
    """Pearson r of two samples as a float; NaN when one of them is constant."""
    if est.std() > 0 and truth.std() > 0:
        return float(np.corrcoef(est, truth)[0, 1])
    return float("nan")


def _error_stats(err, m):
    """bias, sd, rmse and n of the errors err where m is True."""
    e = err[m]
    return {
        "bias": float(e.mean()),
        "sd": float(e.std()),
        "rmse": float(np.sqrt(np.mean(e**2))),
        "n": int(m.sum()),
    }


def recovery_test(make_truth, fit_fn, bvals, sigma, n=2000, seed=0):
    """Pooled recovery test of a fit on simulated Rician data; returns a dict with bias, sd, r, median_abs_error, n.
    make_truth(rng, n, bvals) -> (noise-free signals (n, n_b) with S(b=0) about 1, true target (n,));
    fit_fn(magnitude_signals, bvals) -> estimated target (n,). Complex Gaussian noise of SD sigma per real
    component is added (one channel) and the magnitude is fitted; seed fixes the noise.
    Generate the truth from tissue models that differ from the fitting basis."""
    rng = np.random.default_rng(seed)
    S, truth = make_truth(rng, n, np.asarray(bvals, float))
    M = _rician(rng, S, sigma)
    est = np.asarray(fit_fn(M, np.asarray(bvals, float)), float)
    err = est - truth
    r = _correlation(est, truth)
    return {
        "bias": float(err.mean()),
        "sd": float(err.std()),
        "r": r,
        "median_abs_error": float(np.median(np.abs(err))),
        "n": int(n),
    }


def _adc_power_fit(S, b, sigma, n_channels, iters=200):
    """Fit M^2 = P0 exp(-2 b D) + 2 L sigma^2 per row of S (n, n_b) by damped Gauss-Newton with weights
    1 / Var(M^2) = 1 / (4 sigma^2 P0 exp(-2 b D) + 4 L sigma^4) taken from the current model. Rows are scaled by
    their largest sample, so the result does not depend on the signal scale. Returns (D (n,), no_finite (n,) bool):
    no_finite marks rows whose fitted signal has decayed (or grown) by more than 1e-12 in power between the two
    lowest b-values, the numerical form of a least-squares optimum at infinite |D|; their D is NaN, as for rows
    that are all zero or have no positive sigma."""
    out = np.full(len(S), np.nan)
    gone = np.zeros(len(S), bool)
    m = S.max(1)
    ok = np.isfinite(S).all(1) & (m > 0) & np.isfinite(sigma) & (sigma > 0)
    if not ok.any():
        return out, gone
    P = (S[ok] / m[ok, None]) ** 2
    s2 = ((sigma[ok] / m[ok]) ** 2)[:, None]
    L = float(n_channels)
    c = 2 * L * s2
    span = np.ptp(b)
    # start: log-linear fit of the corrected power (floored at 5 % of the raw power), weights = corrected power
    Pc = np.clip(P - c, np.maximum(0.05 * P, 1e-12), None)
    y = 0.5 * np.log(Pc)
    sw, sb, sbb = Pc.sum(1), Pc @ b, Pc @ (b * b)
    sy, sby = (Pc * y).sum(1), (Pc * y) @ b
    det = sw * sbb - sb**2
    det = np.where(det > 0, det, 1.0)
    u = 2 * (sbb * sy - sb * sby) / det
    d = (sb * sy - sw * sby) / det
    lam = np.full(len(u), 1e-3)
    act = np.arange(len(u))
    for _ in range(iters):
        if act.size == 0:
            break
        Pa, s2a, ca, ua, da, la = P[act], s2[act], c[act], u[act], d[act], lam[act]
        q = np.exp(np.clip(ua[:, None] - 2 * da[:, None] * b[None], -60.0, 60.0))
        w = 1.0 / (4 * s2a * q + 4 * L * s2a**2)
        r = Pa - q - ca
        jd = -2 * b[None] * q
        h11 = (w * q * q).sum(1)
        h12 = (w * q * jd).sum(1)
        h22 = (w * jd * jd).sum(1)
        g1 = (w * q * r).sum(1)
        g2 = (w * jd * r).sum(1)
        a11 = h11 * (1 + la) + 1e-300
        a22 = h22 * (1 + la) + 1e-300
        det = a11 * a22 - h12**2
        det = np.where(det > 0, det, np.inf)
        du = np.clip((a22 * g1 - h12 * g2) / det, -1.0, 1.0)
        dd = np.clip((a11 * g2 - h12 * g1) / det, -0.5 / span, 0.5 / span)
        q_new = np.exp(np.clip((ua + du)[:, None] - 2 * (da + dd)[:, None] * b[None], -60.0, 60.0))
        better = (w * (Pa - q_new - ca) ** 2).sum(1) < (w * r**2).sum(1)
        u[act] = np.where(better, ua + du, ua)
        d[act] = np.where(better, da + dd, da)
        lam[act] = np.clip(np.where(better, la / 3, la * 10), 1e-6, 1e6)
        small = (np.abs(du) < 1e-10) & (np.abs(dd) * span < 1e-10)
        act = act[~(small | (~better & (la >= 1e6)))]
    bs = np.unique(b)
    b2 = bs[bs > bs[0] + 1e-6 * np.abs(bs).max()][0]
    decay = 2 * d * (b2 - bs[0])  # ln of the fitted power ratio between the two lowest b
    none = np.abs(decay) > 27.6  # 27.6 = ln(1e12)
    d[none] = np.nan
    out[ok] = d
    gone[ok] = none
    return out, gone


def adc_fit(signals, bvals, bmax=None, bmin=0.0, noise_sigma=None, n_channels=1):
    """Mono-exponential ADC per voxel from magnitude signals over the b-values in [bmin, bmax]; returns ADC with the
    leading shape of signals, in the inverse unit of bvals (s/mm^2 -> mm^2/s; x1000 for um^2/ms).
    signals: (..., n_b), b-value axis LAST (one curve (n_b,) returns shape (1,)); bvals: (n_b,), every direction
    and repeat listed. bmax=None keeps every b-value; choose the range from the study, task or signal model: a
    stated Gaussian model uses every shell; in vivo shells above about 1500 s/mm^2 bend the curve (kurtosis,
    restriction) and the clinical ADC convention then keeps b <= 1000 s/mm^2.
    noise_sigma=None: log-linear least squares. Voxels with a non-positive sample in the range return NaN (one
    warning with their number). On one-channel data (n_channels = 1) the mean bias is within 0.2 % while the signal
    at the highest b is at least 3 sigma (-2 % at 2.2 sigma, -11 % at 1.5 sigma; D 0.8e-3 mm^2/s, b 0/500/1000
    s/mm^2; closed form E[ln M] = ln A + E1(A^2 / (2 sigma^2)) / 2): keep this default there, on the measured
    magnitudes; after floor_correct per voxel the mean is too high (+3.9 % at 5 sigma, see floor_correct).
    noise_sigma=sigma (SD of one real noise component; a scalar, or an array of the leading shape with NaN results
    where it is not positive) with n_channels (1, or the number of channels of a root-sum-of-squares image):
    weighted Gauss-Newton fit of the power, M^2 = S0^2 exp(-2 b D) + 2 n_channels sigma^2, the exact second moment
    (Miller and Joseph, Magn Reson Imaging 1993;11:1051; Constantinides et al., Magn Reson Med 1997;38:852); no
    sample is clipped. It is the call for root-sum-of-squares data (8 channels, b 0/500/1000/2000, S0 = 20 sigma:
    default -19 %, this fit +0.8 % in the mean and +0.3 % in the median). Voxels whose fitted signal is gone by the
    second b-value have no finite ADC and return NaN, like all-zero voxels (one warning with the numbers). At low
    SNR the voxelwise MEAN of this fit rises (8 channels, b 0/500/1000, S0 = 8 sigma: +7 %, median +2 %; one
    channel, 2.2 sigma at the highest b: +14 %, median +3 %, against -2 % for the default): there average the
    power over a region or repeats first (floor_correct with averaged=True), or report the median."""
    b = np.asarray(bvals, float)
    keep = (b >= bmin - 1e-6) & (b <= (np.inf if bmax is None else bmax) + 1e-6)
    S = np.asarray(signals, float)
    if b.ndim != 1 or S.shape[-1] != b.size:
        raise ValueError(
            f"adc_fit: signals must be (..., n_b) with the b-value axis LAST and bvals (n_b,); got signals {S.shape}, bvals {b.shape}"
        )
    lead = S.shape[:-1] if S.ndim > 1 else (1,)
    S = S.reshape(-1, b.size)[:, keep]
    bk = b[keep]
    if bk.size < 2 or np.ptp(bk) <= 1e-6 * np.abs(bk).max():
        raise ValueError("need at least two distinct b-values within the ADC range")
    if noise_sigma is not None:
        sigma = np.broadcast_to(np.asarray(noise_sigma, float), lead).reshape(-1)
        if not (sigma > 0).any():
            raise ValueError(
                "adc_fit: noise_sigma must be positive (SD of one real noise component, in the unit of signals)"
            )
        adc, gone = _adc_power_fit(S, bk, sigma, n_channels)
        if np.isnan(adc).any():
            warnings.warn(
                f"adc_fit: {int(np.isnan(adc).sum())} of {adc.size} voxels return NaN: {int(gone.sum())} have no finite ADC "
                f"(their power is at or under the noise floor from the second b-value on), the others are all zero "
                f"or have no positive noise_sigma. Average the power over a region first (floor_correct) or mask them.",
                stacklevel=2,
            )
        return adc.reshape(lead)
    bad = ~((S > 0) & np.isfinite(S)).all(1)
    Y = np.log(np.where(bad[:, None], 1.0, np.clip(S, 1e-12, None)))
    A = np.stack([np.ones(keep.sum()), -bk], 1)
    coef, *_ = np.linalg.lstsq(A, Y.T, rcond=None)
    adc = coef[1]
    if bad.any():
        adc[bad] = np.nan
        warnings.warn(
            f"adc_fit: {int(bad.sum())} of {bad.size} voxels have a non-positive sample in the fitted b-range and return "
            f"NaN (background, or signals after floor_correct: pass the uncorrected magnitudes with noise_sigma).",
            stacklevel=2,
        )
    return adc.reshape(lead)


def fit_fixed_basis(signals, bvals, diffusivities, sigma=None, normalize_b0=True, n_channels=1):
    """NNLS signal fractions on a fixed set of compartment diffusivities; returns weights (n_voxels, n_basis) that
    sum to 1 per voxel.
    signals: (n_voxels, n_b) magnitudes or one curve (n_b,): single voxels, or curves of a region averaged as
    POWER, np.sqrt(np.mean(M ** 2, axis=0)); bvals: (n_b,); diffusivities: (n_basis,), any number of compartments,
    in the reciprocal unit of bvals (ValueError on a unit mismatch, see fit_weights).
    sigma: SD of one real noise component of ONE voxel, also for an averaged curve: never divide it by the root of
    the number averaged (averaging does not lower the floor 2 n_channels sigma^2). When given,
    sqrt(max(signals^2 - 2 n_channels sigma^2, 0)) is applied first, as in floor_correct but without a warning
    (n_channels: 1, or the number of channels of a root-sum-of-squares image). That is exact for power averages and
    partial for single voxels (two compartments, true slow fraction 0.30, S0 = 10 sigma, b to 3000 s/mm^2: power
    of 100 voxels 0.30, with sigma / 10 or without sigma 0.41, mean magnitude with sigma / 10 0.37; single voxels
    0.26 with sigma, 0.38 without). normalize_b0: as in fit_weights.
    Choose the basis with calibrate_basis on development data and confirm it with stratified_recovery_test; do not
    copy diffusivities from examples or from a different organ, field or protocol."""
    S = np.atleast_2d(np.asarray(signals, float))
    if sigma is not None:
        S = _floor_corrected(S, sigma, n_channels)[0]
    w = fit_weights(S, bvals, diffusivities, normalize_b0=normalize_b0)
    return w / np.clip(w.sum(1, keepdims=True), 1e-12, None)


def calibrate_basis(
    dev_curves, bvals, candidates, target_fn, sigma=None, rel_tol=0.10, n_channels=1
):
    """Compare candidate fixed bases on pooled DEVELOPMENT curves and diagnose identifiability; returns a dict with
    'ranked', 'best' and 'identifiability'.

    dev_curves: (n_curves, n_b) ROI- or tissue-class-averaged development signals, averaged as POWER when sigma
    is given: np.sqrt(np.mean(M ** 2, axis=0)) over the voxels, not the mean magnitude (averaging gives high
    SNR; keep groups that the study compares, e.g. one curve per tissue class and subject). bvals: (n_b,).
    candidates: dict name -> diffusivity array. target_fn(weights, diffusivities) -> target per curve
    (e.g. lambda w, D: fraction_below(w, D, cutoff)).
    sigma: SD of one real noise component of ONE voxel, never divided by the root of the number averaged
    (averaging does not lower the floor 2 n_channels sigma^2; with the divided value the curves stay uncorrected:
    slow fraction 0.41 for a true 0.30, and a wrong basis ranked first, see fit_fixed_basis). When given,
    floor_correct(dev_curves, sigma, n_channels, averaged=True) is applied first, without a warning (n_channels:
    1, or the number of channels of a root-sum-of-squares image).
    'ranked' is sorted by pooled normalized residual. Each entry has the residual per curve and per
    b-value (look for systematic patterns), the target per curve and 'near_best' (residual within
    (1 + rel_tol) of the best). 'identifiability' reports, per curve, the spread of the target among
    near-best candidates: if it exceeds the tolerance that matters for the study, the data cannot fix
    that parameter; increase flexibility (regularized spectrum, more atoms) or report the dependence."""
    b = np.asarray(bvals, float)
    Y = np.atleast_2d(np.asarray(dev_curves, float))
    if sigma is not None:
        Y = _floor_corrected(Y, sigma, n_channels)[0]
    Yn = _over_lowest_b(Y, b)
    out = []
    for name, D in candidates.items():
        D = np.asarray(D, float)
        w = fit_weights(Yn, b, D, normalize_b0=False)
        pred = w @ np.exp(-np.outer(D, b))
        res = Yn - pred
        out.append(
            {
                "name": name,
                "diffusivities": D.tolist(),
                "residual_rms": float(np.sqrt(np.mean(res**2))),
                "residual_rms_per_curve": np.sqrt(np.mean(res**2, 1)).tolist(),
                "mean_residual_per_b": res.mean(0).tolist(),
                "target_per_curve": np.asarray(target_fn(w, D), float).tolist(),
            }
        )
    out.sort(key=lambda e: e["residual_rms"])
    best = out[0]["residual_rms"]
    for e in out:
        e["near_best"] = e["residual_rms"] <= best * (1 + rel_tol) + 1e-15
    near = np.array([e["target_per_curve"] for e in out if e["near_best"]])
    ident = {
        "n_near_best": int(len(near)),
        "target_spread_per_curve": (near.max(0) - near.min(0)).tolist(),
    }
    return {"ranked": out, "best": out[0]["name"], "identifiability": ident}


def stratified_recovery_test(
    make_truth, fit_fn, bvals, sigma, n=2000, seed=0, n_bins=4, retest_tol=None
):
    """Recovery test on simulated Rician data that reports bias where it matters, not only pooled; returns a dict.

    make_truth(rng, n, bvals) -> (signals (n, n_b), truth (n,)) or (signals, truth, group_labels); draw the truth
    parameters for each compared group from development fits (not from a broad prior).
    fit_fn(magnitude_signals, bvals) -> estimate (n,). sigma: SD per real component of the complex noise added
    (one channel); seed fixes it.
    Returns pooled bias/sd/r, the slope of estimate vs truth (1 = no compression), bias, spread and RMSE
    in n_bins truth-quantile bins and per group, 'worst_abs_bias' and 'worst_rmse' (max over bins and groups).
    Choose settings by the worst bin/group RMSE, which penalizes both bias and voxelwise spread, and then
    check the worst bias against your tolerance: a pooled bias near zero can hide large bias in one tissue,
    minimizing RMSE over a broad prior favours the prior's centre, and minimizing bias alone favours weak
    regularization with unstable voxel values.
    retest_tol: also fit a second, independent noise realization of the same truth and report
    'retest_frac_over_tol', the fraction of voxels whose two estimates differ by more than retest_tol (a direct
    voxelwise test-retest stability check; compare it with the study's stability criterion)."""
    rng = np.random.default_rng(seed)
    b = np.asarray(bvals, float)
    made = make_truth(rng, n, b)
    S, truth = made[0], np.asarray(made[1], float)
    groups = np.asarray(made[2]) if len(made) > 2 else None
    M = _rician(rng, S, sigma)
    est = np.asarray(fit_fn(M, b), float)
    err = est - truth
    slope = float(np.polyfit(truth, est, 1)[0]) if truth.std() > 0 else float("nan")
    edges = np.quantile(truth, np.linspace(0, 1, n_bins + 1))
    bins = []
    for i in range(n_bins):
        m = (truth >= edges[i]) & (
            (truth <= edges[i + 1]) if i == n_bins - 1 else (truth < edges[i + 1])
        )
        if m.any():
            bins.append(
                {"truth_range": [float(edges[i]), float(edges[i + 1])], **_error_stats(err, m)}
            )
    per_group = {}
    if groups is not None:
        for g in np.unique(groups):
            per_group[str(g)] = _error_stats(err, groups == g)
    worst = max([abs(x["bias"]) for x in bins] + [abs(v["bias"]) for v in per_group.values()])
    worst_rmse = max([x["rmse"] for x in bins] + [v["rmse"] for v in per_group.values()])
    r = _correlation(est, truth)
    out = {
        "bias": float(err.mean()),
        "sd": float(err.std()),
        "r": r,
        "slope": slope,
        "bins": bins,
        "groups": per_group,
        "worst_abs_bias": float(worst),
        "worst_rmse": float(worst_rmse),
        "n": int(n),
    }
    if retest_tol is not None:
        M2 = _rician(rng, S, sigma)
        est2 = np.asarray(fit_fn(M2, b), float)
        out["retest_frac_over_tol"] = float(np.mean(np.abs(est2 - est) > retest_tol))
    return out
