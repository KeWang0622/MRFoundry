"""MRFoundry raw-data reconstruction helpers (numpy only; tested in test_rawrecon.py).
Conventions: multi-coil k-space is [coil, ky, kx] with the k = 0 sample at index n//2 of each axis (centred);
images are [coil, y, x] or [y, x]. The FFT pair (fft2c, ifft2c) is centred and orthonormal (norm='ortho'),
as SigPy's sp.fft/sp.ifft: sums of squares are preserved and white k-space noise keeps its variance in the
image; numpy's plain ifft2 (cartesian_image of mrfoundry_reconlib) differs by sqrt(ny nx): say which scaling
you report. A noise SD is the SD of ONE real component. Helpers raise ValueError on a wrong layout and call
warnings.warn when a result depends on a choice the data do not settle.

Result check of a simulated case: python mrfoundry_rawrecon.py --recon-check image.npy truth.npy
[--reference reference.npy] [--region mask.npy] [--min-corr x] [--scale-tol x]  (--api recon_check).
FAIL (exit 1): orientation not identity, or error above that of the reference; WARN: error equal to it.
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

import warnings

import numpy as np

_SAID = set()


def _say(text):
    """Print a line once per process (helpers run inside replica loops)."""
    if text not in _SAID:
        _SAID.add(text)
        print(text, flush=True)


def _warn(text, depth=1):
    """warnings.warn located at the caller of the public helper (depth: helper frames in between)."""
    warnings.warn(text, stacklevel=2 + depth)


def _coil_first(ksp, name, check_layout=True):
    """Layout guard for [coil, ky, kx] k-space: 3-D (error), coil axis not last (error unless check_layout is
    False), real-valued (warning)."""
    k = np.asarray(ksp)
    if k.ndim != 3:
        raise ValueError(f"{name}: k-space of shape {k.shape}; expected a 3-D array [coil, ky, kx]")
    if check_layout and k.shape[2] < k.shape[0] and k.shape[2] < k.shape[1]:
        raise ValueError(
            f"{name}: k-space of shape {k.shape}; expected [coil, ky, kx] with the coil axis first "
            f"(np.moveaxis(ksp, -1, 0) for coil-last data) "
            f"(if the array is [coil, ky, kx] as it stands, pass check_layout=False)"
        )
    if np.isrealobj(k):
        _warn(
            f"{name}: k-space [coil, ky, kx] is real-valued ({k.dtype}): magnitude data or an image, not raw k-space?",
            2,
        )


def _centre_share(a):
    """Share of the energy of a [..., y, x] inside the central eighth of each of the last two axes (at least
    one sample, around the k = 0 index n//2); 0 for an array without energy."""
    e = np.abs(a) ** 2
    t = float(e.sum())
    b = [
        slice(n // 2 - max(n // 8, 1) // 2, n // 2 - max(n // 8, 1) // 2 + max(n // 8, 1))
        for n in a.shape[-2:]
    ]
    return float(e[..., b[0], b[1]].sum()) / t if np.isfinite(t) and t > 0 else 0.0


def _maps_for(x, s, name):
    """Maps [coil, y, x] shaped to multiply images [coil, (echo, ...), y, x]; the coil axis must be first.
    Warns when x holds more than half of its energy at its centre (_centre_share): k-space, not images."""
    if x.ndim != s.ndim:
        if (
            x.ndim < s.ndim
            or x.shape[0] != s.shape[0]
            or x.shape[x.ndim - s.ndim + 1 :] != s.shape[1:]
        ):
            raise ValueError(
                f"{name}: images {x.shape} and maps {s.shape} do not match as [coil, (echo, ...), y, x] "
                f"and [coil, y, x]: put the coil axis first"
            )
        s = s.reshape(s.shape[:1] + (1,) * (x.ndim - s.ndim) + s.shape[1:])
    share = _centre_share(x) if x.ndim >= 3 else 0.0
    if share > 0.5:
        _warn(
            f"{name}: {100 * share:.0f} % of the energy of the input {x.shape} lies in the central eighth of each image "
            f"axis, as in centred k-space and unlike an image (unless its object is point-like at the centre): "
            f"transform with ifft2c first",
            2,
        )
    return s


def fft2c(img, axes=(-2, -1)):
    """Centred orthonormal 2D FFT over axes: img [..., y, x] -> k-space [..., ky, kx] (k = 0 at index n//2)."""
    return np.fft.fftshift(
        np.fft.fft2(np.fft.ifftshift(img, axes=axes), axes=axes, norm="ortho"), axes=axes
    )


def ifft2c(ksp, axes=(-2, -1)):
    """Centred orthonormal 2D inverse FFT over axes: ksp [..., ky, kx] (k = 0 at n//2) -> image [..., y, x]."""
    return np.fft.fftshift(
        np.fft.ifft2(np.fft.ifftshift(ksp, axes=axes), axes=axes, norm="ortho"), axes=axes
    )


def rss(coil_images, axis=0):
    """Root sum of squares over the coil axis: coil_images [coil, ...] -> magnitude image [...].

    axis: the coil axis. The result has a noise floor (never zero-mean noise); for fits at low SNR combine with
    sense_combine instead."""
    return np.sqrt(np.sum(np.abs(coil_images) ** 2, axis=axis))


def image_from_kspace(ksp, encoding_sign=-1, axes=(-2, -1)):
    """Centred orthonormal reconstruction that honours the encoding sign: ksp [..., ky, kx] -> image [..., y, x].

    Standard MRI signal model: s(k) = sum_r m(r) exp(-i 2 pi k.r)  (encoding_sign=-1) -> image = ifft2c(s).
    Some vendors or simulators use exp(+i 2 pi k.r) (encoding_sign=+1) -> image = fft2c(s). Using the wrong
    transform mirrors the image in both axes and, for even matrix sizes, shifts it by one pixel. Read the sign
    from the data documentation; confirm it with direct_dft_signed on a small asymmetric object. axes: the two
    transformed axes."""
    if encoding_sign not in (-1, 1):
        raise ValueError("encoding_sign must be -1 or +1")
    return ifft2c(ksp, axes) if encoding_sign == -1 else fft2c(ksp, axes)


def direct_dft_signed(image, encoding_sign=-1):
    """Explicit-sum forward model for convention checks (no FFT): image [y, x] -> k-space [ky, kx], orthonormal.

    Centred k and r indices (k = 0 and r = 0 at n//2):
    s[ky, kx] = sum_{y, x} m[y, x] exp(encoding_sign * i 2 pi (ky y / ny + kx x / nx)) / sqrt(ny nx).
    It shares no code with fft2c, so it checks the FFT shift, sign and scaling conventions of a pipeline."""
    m = np.asarray(image)
    ny, nx = m.shape
    ky = np.arange(ny) - ny // 2
    kx = np.arange(nx) - nx // 2
    Ey = np.exp(encoding_sign * 2j * np.pi * np.outer(ky, ky) / ny)
    Ex = np.exp(encoding_sign * 2j * np.pi * np.outer(kx, kx) / nx)
    return Ey @ m @ Ex.T / np.sqrt(ny * nx)


# ------------------------------------------------------------------ noise
def noise_covariance(noise):
    """Noise covariance Psi = E[n n^H] from noise-only samples: noise [coil, samples...] -> Psi [coil, coil].

    Any trailing shape is flattened; the coil axis must be first (more channels than samples raises).
    Convention trap: with samples as ROWS (X of shape [samples, coil]) the same matrix is X.T @ X.conj() / N;
    X.conj().T @ X gives conj(Psi), which whitens incorrectly whenever coils are correlated (complex Psi)."""
    n = np.asarray(noise).reshape(np.shape(noise)[0], -1)
    if n.shape[0] > n.shape[1]:
        raise ValueError(
            f"noise_covariance: {n.shape[0]} channels but {n.shape[1]} samples: expected "
            f"[coil, samples] with the coil axis first (pass noise.T for [samples, coil])"
        )
    n = n - n.mean(axis=1, keepdims=True)
    return (n @ n.conj().T) / n.shape[1]


def prewhiten(data, psi):
    """Whiten along the coil axis 0 with W = L^-1 (psi = L L^H): data [coil, ...] -> whitened data [coil, ...].

    Whitened noise has identity covariance (variance 1 per complex sample). Prewhiten the noise scan,
    calibration and imaging data with the same psi, before coil-sensitivity estimation and reconstruction."""
    W = np.linalg.inv(np.linalg.cholesky(psi))
    d = np.asarray(data)
    return np.tensordot(W, d, axes=(1, 0))


def scale_noise_covariance(
    psi_noise, noise_dwell, imaging_dwell, noise_bandwidth_ratio=1.0, imaging_bandwidth_ratio=1.0
):
    """Noise covariance at the imaging dwell from a noise scan at another dwell: psi_noise [coil, coil] -> Psi.

    Thermal noise variance per sample is the noise density times the noise-equivalent bandwidth B_n of the
    receiver filter. For a filter that is flat over the sampled band B_n = 1/dwell, so
    Psi = psi_noise * noise_dwell / imaging_dwell (dwell times in the same unit): the default, and exact only
    under that condition. A filter that rolls off inside the band has B_n = ratio / dwell with ratio < 1
    (measure it with noise_bandwidth); then
    Psi = psi_noise * (noise_dwell / imaging_dwell) * imaging_bandwidth_ratio / noise_bandwidth_ratio.
    noise_bandwidth_ratio: ratio of the noise scan. imaging_bandwidth_ratio: ratio of the imaging readout for
    the covariance of its raw samples; leave it at 1 for the pass-band level, which is what an image of the
    kept part of the readout field of view has (prewhitening, SNR units after remove_readout_oversampling).
    Averaging N acquisitions divides Psi by N."""
    return np.asarray(psi_noise) * (
        (float(noise_dwell) / float(imaging_dwell))
        * (float(imaging_bandwidth_ratio) / float(noise_bandwidth_ratio))
    )


def noise_bandwidth(noise, passband, axis=-1):
    """Noise-equivalent bandwidth of the receiver relative to the sampling bandwidth, measured from noise-only
    samples: noise [coil, ..., n], n consecutive samples of a readout along axis -> (ratio, spectrum [n], se).

    spectrum: noise power along the readout, |centred orthonormal inverse FFT along axis|^2 (the transform of
    ifft2c: index j is column j of such an image, n//2 the centre of the sampled band), averaged over all
    readouts and coils and divided by the sample variance: 1 everywhere for white noise; sqrt(spectrum) is the
    noise SD along the readout direction of the image relative to its nominal value.
    ratio = mean of spectrum over the whole band / mean over its central passband fraction = B_n / B_s, with
    B_n = integral |H(f)|^2 df / |H(f_0)|^2 the noise-equivalent bandwidth of the receiver filter H and
    B_s = 1/dwell the sampling bandwidth (Kellman and McVeigh, Magn Reson Med 2005;54:1439-1447, scale the
    noise with it for images in SNR units). 1 for a filter that is flat over the sampled band. The sample
    variance of the noise scan is ratio times the pass-band level, so an image of the pass band has 1/ratio
    times the noise variance that the samples suggest: pass ratio as noise_bandwidth_ratio to
    scale_noise_covariance.
    passband: fraction of the band, in (0, 1], whose mean is taken as the level |H(f_0)|^2: the part of the
    readout field of view that the image keeps, 1 / readout oversampling (the columns that
    remove_readout_oversampling keeps); no default, because it is a property of the acquisition.
    se: standard error of ratio (a ratio of two means over the readouts; needs two readouts or more, else
    nan). Use samples acquired without RF and gradients, at least [coil, readout, n]; the mean of each coil is
    removed as in noise_covariance."""
    x = np.moveaxis(np.asarray(noise), axis, -1)
    n = x.shape[-1]
    if x.ndim < 2 or n < 4 or not 0 < passband <= 1:
        raise ValueError(
            f"noise_bandwidth: noise of shape {np.shape(noise)} and passband {passband}; expected "
            f"[coil, ..., n] with n >= 4 readout samples along axis and 0 < passband <= 1"
        )
    x = x.reshape(x.shape[0], -1, n)
    x = x - x.mean(axis=(1, 2), keepdims=True)
    p = (
        np.abs(
            np.fft.fftshift(
                np.fft.ifft(np.fft.ifftshift(x, axes=-1), axis=-1, norm="ortho"), axes=-1
            )
        )
        ** 2
    )
    p = p.mean(axis=0)  # [readout, n]: coils of one readout are not independent
    w = max(int(round(passband * n)), 1)
    s = n // 2 - w // 2
    full = p.mean(axis=1)
    band = p[:, s : s + w].mean(axis=1)
    ratio = float(full.mean() / band.mean())
    se = (
        float(np.std(full - ratio * band, ddof=1) / (np.sqrt(len(full)) * band.mean()))
        if len(full) > 1
        else float("nan")
    )
    return ratio, p.mean(axis=0) / full.mean(), se


def snr_units_image(coil_images, psi, n_averages=1, sens=None):
    """Coil combination in SNR units for FULLY SAMPLED data: coil_images [coil, (echo, ...), y, x] -> image whose
    real and imaginary noise each have SD 1, so |image| is SNR (Kellman & McVeigh, MRM 2005).

    coil_images: from ORTHONORMAL transforms (ifft2c) of k-space averaged over n_averages; psi: per-sample noise
    covariance of ONE acquisition at the imaging dwell. sens [coil, y, x] (ONE map set for all echoes): the
    result is sqrt(2) s^H Phi^-1 x / sqrt(s^H Phi^-1 s), Phi = psi/n_averages (complex; 0 where the maps are
    0; input that looks like centred k-space is warned of as in sense_combine). Without sens: sqrt(2) times
    the root-sum-of-squares of the prewhitened images (same scale at high SNR, magnitude). Limit: after
    GRAPPA or SENSE at acceleration R the noise SD is g sqrt(R) times larger and varies over the image
    (g >= 1, the geometry factor): divide the reconstruction by pseudo_replica(..., per_component=True)
    instead. Check with a pure-noise or pseudo-replica run: the SD of the real part must be 1. Never
    estimate the noise SD from low-magnitude pixels of the same image: selecting by magnitude biases it."""
    x = np.asarray(coil_images, complex)
    phi = np.asarray(psi, complex) / float(n_averages)
    W = np.linalg.inv(np.linalg.cholesky(phi))
    xw = np.tensordot(W, x, axes=(1, 0))
    if sens is None:
        return np.sqrt(2.0) * np.sqrt(np.sum(np.abs(xw) ** 2, axis=0))
    sw = _maps_for(xw, np.tensordot(W, np.asarray(sens, complex), axes=(1, 0)), "snr_units_image")
    num = np.sum(np.conj(sw) * xw, axis=0)
    den = np.sqrt(np.sum(np.abs(sw) ** 2, axis=0))
    return np.sqrt(2.0) * num / np.maximum(den, 1e-30)


# ------------------------------------------------------------------ result checks
def orientation_check(image, reference, mask=None, max_shift=2):
    """Which flip/transpose and circular shift maps image onto reference, 2-D magnitudes, correlation inside
    mask -> (name, (dy, dx), corr, table of the 5 best); a correct reconstruction gives ('identity', (0, 0), ...).

    Use after reconstructing data simulated from a known asymmetric object with an independent forward model
    (direct_dft_signed, or direct_dft of mrfoundry_reconlib for non-Cartesian k). name is one of identity,
    flip_y, flip_x, flip_xy and their transpose_ forms; shifts within max_shift pixels of 0 and of half the
    field of view are tried (a missing fftshift shows as a shift of n//2). mask: bool [y, x] of reference.
    Equal correlations (a reference that a flip and shift maps onto itself) answer identity: such a flip
    cannot be seen, use an asymmetric object. A match only says that the layout agrees: recon_check also
    compares the error."""
    a = np.abs(np.asarray(image))
    r = np.abs(np.asarray(reference))
    if a.ndim != 2 or r.ndim != 2 or (a.shape != r.shape and a.shape != r.shape[::-1]):
        raise ValueError(
            f"orientation_check: need two 2-D images [y, x] of the same matrix, got {a.shape} and {r.shape}"
        )
    if a.shape != r.shape:  # transposed non-square image
        t = orientation_check(a.T, r, mask, max_shift)

        def transposed(name):
            return "transpose" if name == "identity" else "transpose_" + name

        return (transposed(t[0]),) + t[1:3] + ([(c, transposed(n), sh) for c, n, sh in t[3]],)
    cands = {"identity": a, "flip_y": a[::-1], "flip_x": a[:, ::-1], "flip_xy": a[::-1, ::-1]}
    if a.shape[0] == a.shape[1]:
        cands.update(
            {
                "transpose": a.T,
                "transpose_flip_y": a.T[::-1],
                "transpose_flip_x": a.T[:, ::-1],
                "transpose_flip_xy": a.T[::-1, ::-1],
            }
        )
    m = np.ones(r.shape, bool) if mask is None else np.asarray(mask, bool)

    def corr(u, v):
        u = u[m] - u[m].mean()
        v = v[m] - v[m].mean()
        return float(np.sum(u * v) / np.sqrt(np.sum(u * u) * np.sum(v * v) + 1e-30))

    small = range(-max_shift, max_shift + 1)
    table = [
        (corr(np.roll(c, (hy + dy, hx + dx), (0, 1)), r), name, (hy + dy, hx + dx))
        for name, c in cands.items()
        for hy in (0, c.shape[0] // 2)
        for hx in (0, c.shape[1] // 2)
        for dy in small
        for dx in small
    ]
    # ties within rounding (an object that a flip and shift maps onto itself): identity and the smaller shift first
    table.sort(key=lambda z: (-round(z[0], 9), z[1] != "identity", abs(z[2][0]) + abs(z[2][1])))
    return table[0][1], table[0][2], table[0][0], table[:5]


def recon_check(image, truth, region=None, reference=None, min_corr=None, scale_tol=None):
    """Result check of a reconstruction of SIMULATED data against the object it was simulated from: image, truth
    [y, x] -> dict(ok, lines, orientation, shift, corr, scale, nrmse, nrmse_reference); prints one line per check.

    Magnitudes are compared inside region (bool [y, x]; default: everywhere); image and truth in the same
    units. Lines start with PASS, FAIL, WARN or NOT CHECKED; ok is False when any line is FAIL.
    orientation: FAIL unless orientation_check gives identity and shift (0, 0); WARN when the truth is mapped
    onto itself by a flip and shift (that flip cannot be detected: use an asymmetric object).
    error: nrmse is ||image| - |truth|| / ||truth|| without a scale fit. With reference (the zero-filled image
    of the same data) it must not exceed nrmse_reference, the same error of the reference. Above it: FAIL, the
    reconstruction is worse than doing nothing (aliased, unfilled, noise-amplified or mis-scaled). Equal to it
    (relative difference below 1e-9): WARN, nothing was gained over the reference (the same image passed
    twice, or fully sampled data, where the zero-filled image is the right one). Below it: PASS.
    corr (magnitude correlation) and scale (least-squares a of a |image| ~ |truth|; 1 = same units) are printed
    and get a verdict only when you pass min_corr (corr >= min_corr) or scale_tol (|scale - 1| <= scale_tol):
    there is no default, state the value your study needs.
    Command form (exit status 1 on FAIL): python mrfoundry_rawrecon.py --recon-check image.npy truth.npy
    [--reference reference.npy] [--region mask.npy] [--min-corr x] [--scale-tol x]"""
    a = np.abs(np.asarray(image))
    t = np.abs(np.asarray(truth))
    reg = None if region is None else np.asarray(region, bool)
    name, shift, corr, best = orientation_check(a, t, reg)
    shift = tuple(int(s) for s in shift)
    ident = name == "identity" and shift == (0, 0)
    twin = [b for b in best[1:] if round(b[0], 9) == round(corr, 9)]
    out = {
        "orientation": name,
        "shift": shift,
        "corr": corr,
        "scale": None,
        "nrmse": None,
        "nrmse_reference": None,
    }
    lines = [
        ("PASS" if ident else "FAIL")
        + f" orientation: {name}, shift {shift}"
        + (
            ""
            if ident
            else " (expected identity, (0, 0): axis order, encoding sign or centring differ from the truth)"
        )
    ]
    if ident and twin:
        lines.append(
            f"WARN orientation: {twin[0][1]} with shift {tuple(int(v) for v in twin[0][2])} fits equally well: the truth is "
            f"symmetric under it, so this check cannot see that flip; use an asymmetric object"
        )
    if a.shape != t.shape:
        lines.append(f"NOT CHECKED error: image {a.shape} and truth {t.shape} differ in shape")
    else:
        e = nrmse(t, a, reg, fit_scale=False)[0]
        ef, s = nrmse(t, a, reg)
        out.update(nrmse=e, scale=float(np.real(s)))
        txt = f"NRMSE {e:.4g} without scale fit ({ef:.4g} with the fitted scale {out['scale']:.4g})"
        if reference is None:
            lines.append(
                f"NOT CHECKED error: {txt}; pass reference= the zero-filled image of the same data for a verdict"
            )
        else:
            er = nrmse(t, np.abs(np.asarray(reference)), reg, fit_scale=False)[0]
            out["nrmse_reference"] = er
            if abs(e - er) <= 1e-9 * max(e, er) or max(e, er) < 1e-12:
                lines.append(
                    f"WARN error: {txt}; the image has the error of the reference ({er:.4g}): nothing was gained "
                    f"over it (same image passed twice, or fully sampled data)"
                )
            elif e < er:
                lines.append(f"PASS error: {txt}, below the reference {er:.4g}")
            else:
                lines.append(
                    f"FAIL error: {txt}, above the reference {er:.4g}: worse than no reconstruction"
                )
        if min_corr is None:
            lines.append(f"NOT CHECKED correlation: {corr:.4f} (no min_corr given)")
        else:
            lines.append(
                ("PASS" if corr >= min_corr else "FAIL")
                + f" correlation: {corr:.4f} (min_corr {min_corr:g})"
            )
        if scale_tol is None:
            lines.append(
                f"NOT CHECKED scale: {out['scale']:.4g} (1 = same units as the truth; no scale_tol given)"
            )
        else:
            lines.append(
                ("PASS" if abs(out["scale"] - 1) <= scale_tol else "FAIL")
                + f" scale: {out['scale']:.4g} (scale_tol {scale_tol:g})"
            )
    for line in lines:
        print(line, flush=True)
    out.update(ok=not any(line.startswith("FAIL") for line in lines), lines=lines)
    return out


# ------------------------------------------------------------------ readout oversampling
def remove_readout_oversampling(ksp, factor=2, axis=-1):
    """Crop a readout oversampled by factor (FOV x factor) to the nominal FOV: ksp [..., n] along axis -> k-space
    with int(n // factor) samples along axis (k = 0 stays at n//2; orthonormal, voxel values unchanged).

    Transforms along the readout axis, keeps the central 1/factor of the image (centred on index n//2) and
    transforms back."""
    ksp = np.asarray(ksp)
    n = ksp.shape[axis]
    m = int(n // factor)
    img = np.fft.fftshift(
        np.fft.ifft(np.fft.ifftshift(ksp, axes=axis), axis=axis, norm="ortho"), axes=axis
    )
    s = n // 2 - m // 2
    img = np.take(img, np.arange(s, s + m), axis=axis)
    return np.fft.fftshift(
        np.fft.fft(np.fft.ifftshift(img, axes=axis), axis=axis, norm="ortho"), axes=axis
    )


# ------------------------------------------------------------------ GRAPPA
def grappa_2d(ksp, R, acs, kernel_kx=5, lamda=1e-3, offset=None, check_layout=True):
    """GRAPPA for 2D Cartesian data undersampled by R along ky: ksp [coil, ky, kx] with zeros at missing lines
    -> filled k-space [coil, ky, kx] (acquired samples unchanged; image: rss(ifft2c(...)) or sense_combine).

    ksp: acquired lines every R along ky plus any acquired ACS lines; acs: [coil, n_acs, kx] fully sampled
    calibration block (contiguous lines; may be taken from ksp). Kernel: the two nearest acquired
    lines (y0, y0 + R) x kernel_kx readout neighbours from all coils, one weight set per
    missing offset 1..R-1, Tikhonov-regularized (lamda relative to the source energy).
    offset: residue of the regular lines modulo R (default: most common residue). acs may be narrower than
    ksp along kx (centre-square or separate calibration data of the same coils and line spacing).
    grappa_from_mask derives R, offset and the ACS from the mask: prefer it. Warns when lines between the first
    and the last acquired line stay empty (R or offset do not match the data). check_layout: an array whose
    last axis is shorter than both others is taken for coil-last data and raises; pass False for a
    [coil, ky, kx] block with fewer kx samples than coils and than ky lines."""
    _coil_first(ksp, "grappa_2d", check_layout)
    ksp = np.asarray(ksp, complex)
    C, ny, nx = ksp.shape
    acs = np.asarray(acs, complex)
    hk = kernel_kx // 2
    acquired = np.any(np.abs(ksp) > 0, axis=(0, 2))
    idx = np.nonzero(acquired)[0]
    off = np.bincount(idx % R, minlength=R).argmax() if offset is None else int(offset) % R

    def kernel(k, y0, x):
        """Samples of all coils on the lines y0 and y0 + R of k, kernel_kx columns around x."""
        return np.concatenate(
            [k[:, y0, x - hk : x + hk + 1].ravel(), k[:, y0 + R, x - hk : x + hk + 1].ravel()]
        )

    weights = {}
    na = acs.shape[1]
    if R > 1:  # one source matrix for the weights of every missing offset
        fitted = [(y0, x) for y0 in range(na - R) for x in range(hk, acs.shape[2] - hk)]
        S = np.array([kernel(acs, y0, x) for y0, x in fitted])
        G = S.conj().T @ S
        lam = lamda * np.real(np.trace(G)) / G.shape[0]
        for d in range(1, R):
            T = np.array([acs[:, y0 + d, x] for y0, x in fitted])
            weights[d] = np.linalg.solve(G + lam * np.eye(G.shape[0]), S.conj().T @ T)
    pad = np.zeros((C, ny + 2 * R, nx + 2 * hk), complex)
    pad[:, R : R + ny, hk : hk + nx] = ksp  # line y, column x of ksp at [y + R, x + hk]
    out = ksp.copy()
    for y in range(ny):
        if acquired[y]:
            continue
        d = (y - off) % R
        if d:
            rows = np.array([kernel(pad, y - d + R, x + hk) for x in range(nx)])
            out[:, y, :] = (rows @ weights[d]).T
    if idx.size:
        left = ~np.any(np.abs(out[:, idx[0] : idx[-1] + 1]) > 0, axis=(0, 2))
        if left.any():
            _warn(
                f"grappa_2d: {int(left.sum())} lines between the first and the last acquired line were not filled: "
                f"R = {R}, offset = {int(off)} do not match the data (read them with sampling_pattern)"
            )
    return out


def sampling_pattern(mask):
    """Undersampling pattern of a sampling mask [ky] or [ky, kx] (any sample on a line counts) -> dict(R, offset,
    acs=(first, last) calibration lines, n_acs, regular, n_lines, irregularity, n_missing).

    R is the spacing of the acquired lines OUTSIDE the contiguous calibration block around the centre (never
    1/spacing, never estimated from lines that include the block). regular is True only when the mask equals
    that block plus the complete lattice offset + j R between the first and the last acquired line; otherwise
    irregularity says what differs: acquired lines off the lattice, or n_missing lattice lines missing (GRAPPA
    cannot fill around those). GRAPPA fits its weights at n_acs - R line positions of the block. Use it instead
    of re-deriving R by hand."""
    m = np.asarray(mask, bool)
    if m.ndim == 2:
        m = m.any(axis=1)
    ny = len(m)
    idx = np.flatnonzero(m)
    if idx.size == 0:
        raise ValueError("empty sampling mask")
    runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    c = ny // 2
    acs = max(runs, key=lambda r: (len(r), -min(abs(r[0] - c), abs(r[-1] - c))))
    lo, hi = int(acs[0]), int(acs[-1])
    outer = idx[(idx < lo) | (idx > hi)]
    # the most common gap: a gap that jumps over the calibration block is a multiple of R
    R = int(np.bincount(np.diff(outer)).argmax()) if outer.size >= 2 else 1
    offset = int(np.bincount(outer % R, minlength=R).argmax()) if outer.size else 0
    pred = np.zeros(ny, bool)
    pred[lo : hi + 1] = True
    pred[offset::R] = True
    seg = slice(int(idx[0]), int(idx[-1]) + 1)
    extra = np.flatnonzero(m[seg] & ~pred[seg]) + int(idx[0])
    missing = np.flatnonzero(pred[seg] & ~m[seg]) + int(idx[0])
    why = []
    if extra.size:
        why.append(
            f"{extra.size} acquired line(s) off the lattice {offset} + {R} j (first: line {int(extra[0])})"
        )
    if missing.size:
        why.append(
            f"{missing.size} lattice line(s) missing between lines {int(idx[0])} and {int(idx[-1])} (first: line {int(missing[0])})"
        )
    return {
        "R": R,
        "offset": offset,
        "acs": (lo, hi),
        "n_acs": int(hi - lo + 1),
        "regular": not why,
        "n_lines": int(idx.size),
        "irregularity": "; ".join(why),
        "n_missing": int(missing.size),
    }


def grappa_from_mask(ksp, mask, kernel_kx=5, lamda=1e-3, check_layout=True):
    """GRAPPA with the pattern read from the mask: ksp [coil, ky, kx], mask [ky] or [ky, kx] (undersampled along
    ky) -> (filled k-space [coil, ky, kx], pattern dict of sampling_pattern); image: rss(ifft2c(filled)).

    R and the line offset come from the lines outside the calibration block, the calibration from the
    contiguous centre block; samples outside the mask are zeroed first; kernel_kx and lamda as in grappa_2d.
    A [ky, kx] mask may sample the block lines only over a centre range of kx (centre-square calibration):
    the weights are fitted there and those lines are filled outside it. Prewhiten the data (prewhiten) before
    calling it. Raises ValueError, naming the irregularity, instead of returning k-space with holes: lattice
    lines missing or sampled in part (random masks: use sense_cg with coil_maps_from_acs), data or mask
    undersampled along kx (call with ksp.swapaxes(-1, -2) and the transposed mask, swap the result back), a
    coil-last array (last axis shorter than both others; check_layout=False for a [coil, ky, kx] block with
    fewer kx samples than coils and than ky lines). Acquired lines off the lattice are kept as they are
    (pattern['regular'] is False). A mask without gaps returns the data unchanged (R = 1)."""
    _coil_first(ksp, "grappa_from_mask", check_layout)
    k0 = np.asarray(ksp)
    m0 = np.asarray(mask, bool)
    if (
        m0.ndim not in (1, 2)
        or m0.shape[0] != k0.shape[1]
        or (m0.ndim == 2 and m0.shape[1] != k0.shape[2])
    ):
        raise ValueError(
            f"grappa_from_mask: mask {m0.shape} does not match ksp {k0.shape} as [ky] or [ky, kx] and [coil, ky, kx]"
            + (
                ": the mask runs along kx; call with ksp.swapaxes(-1, -2) and swap the result back"
                if m0.ndim == 1 and m0.shape[0] == k0.shape[2]
                else ""
            )
        )
    swap = (
        "grappa_from_mask fills along ky (axis -2), but the {} undersampled along kx (last axis): call it with "
        "ksp.swapaxes(-1, -2) (and the mask transposed) and swap the result back"
    )
    along_kx = m0.any(axis=0) if m0.ndim == 2 else np.any(np.abs(k0) > 0, axis=(0, 1))
    cols = np.flatnonzero(along_kx)
    if cols.size and not along_kx[cols[0] : cols[-1] + 1].all():
        raise ValueError(swap.format("mask is" if m0.ndim == 2 else "data are"))
    pat = sampling_pattern(mask)
    if pat["n_missing"]:
        raise ValueError(
            f"grappa_from_mask: irregular sampling ({pat['irregularity']}; pattern {pat}): "
            f"use sense_cg with coil_maps_from_acs instead"
        )
    m = m0.any(axis=1) if m0.ndim == 2 else m0
    k = np.asarray(ksp, complex) * m[None, :, None]
    if pat["R"] <= 1:
        return k, pat
    lo, hi = pat["acs"]
    if pat["n_acs"] < pat["R"] + 2:
        raise ValueError(
            f"calibration block of {pat['n_acs']} lines is too small for R = {pat['R']}"
        )
    part = np.zeros(len(m), bool)
    cal = slice(None)
    if m0.ndim == 2:
        c = np.flatnonzero(m0.any(axis=0))
        part = m & ~m0[:, c[0] : c[-1] + 1].all(axis=1)
    if part.any():  # centre-square calibration: block lines sampled in part
        bad = np.flatnonzero(
            part
            & (
                ((np.arange(len(m)) - pat["offset"]) % pat["R"] == 0)
                | (np.arange(len(m)) < lo)
                | (np.arange(len(m)) > hi)
            )
        )
        c = np.flatnonzero(m0[lo : hi + 1].all(axis=0))
        if bad.size or c.size < kernel_kx or c[-1] - c[0] + 1 != c.size:
            raise ValueError(
                f"grappa_from_mask: {int(part.sum())} ky lines are sampled only in part along kx"
                + (
                    f" (line {int(bad[0])} is a lattice line or lies outside the calibration block {lo}-{hi})"
                    if bad.size
                    else f" and the calibration block {lo}-{hi} has {c.size} fully sampled columns (need {kernel_kx} contiguous)"
                )
            )
        k = np.asarray(ksp, complex) * m0[None]
        cal = slice(int(c[0]), int(c[-1]) + 1)
    out = grappa_2d(
        k * ~part[None, :, None],
        pat["R"],
        k[:, lo : hi + 1, cal],
        kernel_kx=kernel_kx,
        lamda=lamda,
        offset=pat["offset"],
        check_layout=check_layout,
    )
    return (np.where(m0[None], k, out) if part.any() else out), pat


# ------------------------------------------------------------------ coil combination
def sense_combine(coil_images, sens, psi=None):
    """Phase-preserving coil combination sum_c conj(s_c) x_c / sum_c |s_c|^2: coil_images [coil, (echo, ...), y, x]
    with ONE map set sens [coil, y, x] for all echoes -> complex image [(echo, ...), y, x].

    With psi (noise covariance [coil, coil]): s^H Psi^-1 x / s^H Psi^-1 s. Unlike RSS, the result is linear in
    the data: noise stays complex Gaussian (no magnitude noise floor added by the combination), which matters
    for multi-echo fits at low SNR. sens from coil_maps_from_acs or ESPIRiT, estimated once (first echo) and
    reused: fresh maps per echo remove the phase evolution between echoes. The coil axis must be first.
    Where the maps are 0 (coil_maps_from_acs: no calibration signal) the result is 0.
    Warns (values unchanged) when more than half of the energy of coil_images lies in the central eighth of
    each image axis (1/64 of the samples): that is centred k-space, to be transformed with ifft2c first. Why
    this separates: k-space of a uniform object L voxels wide has about (1 - 16 / (pi^2 L))^2 of its energy
    there (the tail of sinc^2, close for L >= 16; computed: over half for L >= 8); with noise of energy N
    next to signal energy S the share c becomes (S c + N / 64) / (S + N), under one half for N above about
    0.8 S (c = 0.9). An image of a centred uniform disc of diameter d matrix widths has 1 / (16 pi d^2),
    over half only for d up to 0.2: a point-like object at the image centre is the known false alarm. Not
    flagged: k-space that noisy, of an object under 7 voxels wide or with k = 0 more than 1/16 of the
    matrix from the array centre, and noise alone (the same in both domains): no warning does not prove
    that the input is images."""
    x = np.asarray(coil_images, complex)
    s = _maps_for(x, np.asarray(sens, complex), "sense_combine")
    if psi is not None:
        P = np.linalg.inv(np.asarray(psi, complex))
        s2 = np.tensordot(P, s, axes=(1, 0))
        return np.sum(np.conj(s2) * x, 0) / np.maximum(np.real(np.sum(np.conj(s2) * s, 0)), 1e-12)
    return np.sum(np.conj(s) * x, 0) / np.maximum(np.sum(np.abs(s) ** 2, 0), 1e-12)


# ------------------------------------------------------------------ partial Fourier
def pocs_partial_fourier(ksp, sampled, n_iter=30, center_lines=None, axis=-2):
    """POCS partial-Fourier reconstruction for asymmetric sampling along one axis: ksp [..., ky, kx] with zeros
    where not acquired -> complex image [..., y, x] (ifft2c scaling) with the low-resolution phase estimate.

    sampled: boolean mask over axis (True for acquired lines, contiguous from one edge past the centre); a 2-D
    mask [ky, kx] is reduced along the other axis. The phase comes from the symmetric central region
    (center_lines; default 2 * (number of lines past the centre)); the image magnitude is then iterated n_iter
    times with that phase while keeping acquired data. Compare with zero filling, which blurs along the axis."""
    ksp = np.asarray(ksp, complex)
    ax = axis % ksp.ndim
    n = ksp.shape[ax]
    sampled = np.asarray(sampled, bool)
    if sampled.ndim == 2:
        sampled = sampled.any(axis=1 if ax == ksp.ndim - 2 else 0)
    if sampled.shape != (n,):
        raise ValueError(
            f"pocs_partial_fourier: sampled {sampled.shape} does not match the {n} lines of axis {axis} of ksp {ksp.shape}"
        )
    c = n // 2
    if center_lines is None:
        acq = np.nonzero(sampled)[0]
        half = min(c - acq.min(), acq.max() - c)
        center_lines = 2 * half
    shp = [1] * ksp.ndim
    shp[ax] = n
    win = np.zeros(n)
    h = center_lines // 2
    win[c - h : c + h] = np.hanning(2 * h) if h > 0 else 1
    lowres = ifft2c(ksp * win.reshape(shp))
    phase = np.exp(1j * np.angle(lowres))
    m = sampled.reshape(shp)
    img = ifft2c(ksp)
    for _ in range(n_iter):
        img = np.abs(img) * phase
        k = fft2c(img)
        k = np.where(m, ksp, k)
        img = ifft2c(k)
    return img


# ------------------------------------------------------------------ SENSE and SNR
def _rings(m, n_rings=4):
    """Ring index of every sampled position: n_rings rings of equal count by k-space radius (0: centre; -1: not
    sampled). The radius is in units of half the matrix along each axis."""
    jj, ii = np.indices(m.shape)
    rad = np.hypot(
        (jj - m.shape[0] // 2) / (m.shape[0] / 2), (ii - m.shape[1] // 2) / (m.shape[1] / 2)
    ).ravel()
    pos = np.flatnonzero(m.ravel())
    pos = pos[np.argsort(rad[pos], kind="stable")]
    ring = np.full(m.size, -1)
    ring[pos] = (np.arange(pos.size) * min(n_rings, max(pos.size, 1))) // max(pos.size, 1)
    return ring.reshape(m.shape)


def _risk_first_minimum_per_ring(steps, resid, y, z, ring, noise_var=None):
    """Number of CG iterations at the first minimum of an estimate of the squared image error
    -> (n, image of the full run, iterations of the full run, noise variance per coil); n is that of the full
    run, and the variance None, when stopping earlier is not estimated to help (data fitted to rounding, fewer
    than two iterations, or the estimated error at the first minimum is not below that of the full run).

    steps(data) yields the CG iterates from zero (the zero start first); resid(data, x) is the data-space
    residual; y [coil, ...] the data; z unit-variance complex noise at the samples; ring: ring index of every
    sample (-1: none), the last ring the outermost.
    With x_K the last iterate for y, x* the object and w everything in the data that the model A x does not
    explain, ||x_k - x*||^2 = ||x_k - x_K||^2 + 2 Re<x_k - x_K, x_K - x*> + const. For Gaussian w with covariance
    S the middle term has the expectation 2 tr(S A_K+^H dx_k/dy) + const (projected GSURE, Eldar, IEEE Trans.
    Signal Process. 2009; used for the number of iterations by Giryes et al., Appl. Comput. Harmon. Anal.
    2011). S is taken diagonal with, per coil and ring, v = ||resid(y)||^2 / ||resid(z)||^2 (the run on unit
    noise supplies the degrees of freedom), never below the noise variance v0: noise_var, else v of the
    outermost ring, where signal and map error are smallest. The
    trace is a Monte-Carlo divergence (Ramani et al., IEEE Trans. Image Process. 2008) with the probe
    q = sqrt(v) z: risk_k = ||x'_k - x_K||^2 + 2 Re<A_K+ q, (x'_k - x_k) / eps>, x'_k the iterates for y + eps q,
    and risk_K = 2 ||A_K+ q||^2."""

    def last(data):
        n = -1
        for x in steps(data):
            n += 1
        return x, n

    x, done = last(y)
    d = resid(y, x)
    if done < 2 or np.vdot(d, d).real <= np.finfo(float).eps * np.vdot(y, y).real:
        return done, x, done, None
    dz = resid(z, last(z)[0])
    sel = ring >= 0
    idx = ring[sel]
    nr = int(idx.max()) + 1

    def power(a):
        """Energy of a [coil, ...] per coil and ring."""
        return np.array([np.bincount(idx, weights=np.abs(c[sel]) ** 2, minlength=nr) for c in a])

    v = power(d) / np.maximum(power(dz), 1e-300)
    v0 = (
        v[:, -1]
        if noise_var is None
        else np.broadcast_to(np.asarray(noise_var, float), v.shape[:1])
    )
    q = np.zeros_like(z)
    q[:, sel] = z[:, sel] * np.sqrt(np.maximum(v, v0[:, None]))[:, idx]
    xq = last(q)[0]
    eps = 0.01
    n = -1
    low = None
    for xk, xp in zip(steps(y), steps(y + eps * q)):
        n += 1
        if n == 0:  # the zero start of both runs
            continue
        risk = float(np.sum(np.abs(xp - x) ** 2)) + 2 * float(np.real(np.vdot(xq, xp - xk))) / eps
        if low is not None and risk > low:
            n -= 1
            break
        low = risk
    if low is None or low >= 2 * float(np.vdot(xq, xq).real):
        return done, x, done, None
    return n, x, done, v0


def _sense_cg_steps(ksp, m, sens, lamda, n_iter):
    """CG iterations of sense_cg from zero as a generator: yields the zero start, then x after every
    iteration; ends after n_iter iterations, at convergence, or at once for data without signal. The
    generator returns True in the last two cases (converged)."""

    def A(x):
        return fft2c(sens * x[None]) * m

    def AH(y):
        return np.sum(sens.conj() * ifft2c(y * m), axis=0)

    b = AH(ksp)
    x = np.zeros_like(b)
    r = b.copy()
    p = r.copy()
    rs = np.vdot(r, r).real
    yield x
    if rs == 0:  # no data (empty slice): zeros, not 0/0
        return True
    for _ in range(n_iter):
        Ap = AH(A(p)) + lamda * p
        a = rs / np.vdot(p, Ap).real
        x = x + a * p
        r = r - a * Ap
        rn = np.vdot(r, r).real
        yield x
        if rn < 1e-20 * np.vdot(b, b).real:
            return True
        p = r + (rn / rs) * p
        rs = rn
    return False


def _sense_cg_loop(ksp, m, sens, lamda, n_iter):
    """Last iterate of _sense_cg_steps -> (x, converged)."""
    steps = _sense_cg_steps(ksp, m, sens, lamda, n_iter)
    while True:
        try:
            x = next(steps)
        except StopIteration as end:
            return x, end.value


def sense_cg(ksp, mask, sens, lamda=None, n_iter=None, check_layout=True, noise_var=None):
    """Cartesian CG-SENSE, min ||M F S x - ksp||^2 + lamda ||x||^2: ksp [coil, ky, kx], zeros where not sampled,
    -> complex image [y, x], in the units of the data when sum_c |sens|^2 = 1.

    mask: sampled positions, bool [ky, kx] or [ky]; sens: coil maps [coil, y, x] in the orientation of ifft2c
    images (coil_maps_from_acs gives sum |s|^2 = 1, and 0 where it finds no calibration signal: the image is
    0 there; lamda is relative to that scale).
    lamda (0 when omitted) and n_iter (50 when omitted): give either one and exactly that problem is solved.
    Give NEITHER and the iterate with the lowest estimated error is returned (early stopping regularizes; 50
    unregularized iterations amplify noise at R >= 3, worse than zero filling): the first minimum over the
    iterations of an estimate of the squared image error (projected GSURE, Eldar, IEEE Trans. Signal Process.
    2009, with a Monte-Carlo divergence, Ramani et al., IEEE Trans. Image Process. 2008; for the number of
    iterations: Giryes et al., Appl. Comput. Harmon. Anal. 2011).
    The disturbance it counts is all that the model does not explain, noise and the error of the maps (later
    iterations amplify both), taken as independent between samples with a variance per coil and per ring of
    k-space radius (4 rings of equal count), read from the residuals of the 50-iteration run and never below
    the noise variance. The number of rings is a choice, not derived: of 448 simulated acquisitions the
    returned image is more than 1.2 times the error of the best iterate, or not below zero filling or 50
    iterations where the best iterate is, in 11 with 4 rings, 21 with 2 and 20 with 8.
    noise_var: that noise variance, E|n|^2 of a complex k-space sample, one value or one per coil
    (np.real(np.diag(psi)) at the imaging dwell; 1 for data from prewhiten); no effect when lamda or n_iter
    is given. Omitted, the variance of the outermost ring takes its place and is printed: within 20 % of the
    noise variance for a noise SD of 4 % of the object magnitude or more, above it for less noise, where map
    error remains in that ring (up to 1.7 times at 1.5 to 2 %, 2.2 times at 0.8 %, 3 to 4 times at 0.4 %, 9
    to 12 times at 0.2 %). Noise levels here: SD of the noise in a fully sampled coil image, sqrt(E|n|^2),
    over the median root-sum-of-squares magnitude of the object; simulated acquisitions.
    Cost: three runs of 50 iterations and three up to the stop. One line names the iteration; pass it as
    n_iter to repeat the result at the plain cost. Inside pseudo_replica pass the n_iter of the printed line.
    Images fitted together (echoes, b-values, inversion times) take ONE n_iter, the median of their printed
    iterates rounded down, not a stop each: in 168 simulated series (R 3 and 4, noise up to 4 %) the fitted
    T2, D or T1 has a median error of 3.0 to 4.9 % with a stop each and of 2.0 to 3.8 % with that n_iter
    (the bias of fine structure in a b-value series grows); an n_iter far above the printed ones is worse
    than a stop each (20 for all echoes: 8.2 %). Data that the model fits to rounding (relative residual
    below sqrt(machine epsilon): noise-free simulation with exact maps), or for which stopping early is not
    estimated to lower the error, run all 50 iterations.
    Where it fails (simulated acquisitions, maps fitted to 12 to 32 centre lines, R 2 to 6): random lines
    with noise of 2 % or less stop late for some patterns (R >= 5: error up to 1.4 times that of the best
    iterate and above zero filling; R = 2 with 12 centre lines: up to 2.2 times, all 50 iterations at worst);
    noise of 0.8 % or less can stop early (up to 1.19 times the best iterate; noise-free data: above the
    50-iteration result); where the best iterate is less than 3 % below zero filling or 50 iterations, the
    returned one may be above them.
    The estimate targets the squared error of the complex image against the noise-free object over the whole
    matrix, background included: inside the object the best iterate is later in two acquisitions of three
    (the returned image has up to 1.34 times the best error there where it meets the requirement above), and
    a magnitude error against a reference from the same acquisition (root sum of squares of the full data,
    whose noise floor favours noisier iterates) has its minimum at a later iterate still, so for a region or
    a reference of your own choose n_iter with rank_reconstructions.
    Warns when the loop ended before convergence (the image depends on n_iter), an outer band of the stored
    matrix was never sampled, or there are no more data than unknowns. All-zero data give zeros.
    check_layout: an array whose last axis is shorter than both others is taken for coil-last data and
    raises; pass False for a [coil, ky, kx] block with fewer kx samples than coils and than ky lines."""
    _coil_first(ksp, "sense_cg", check_layout)
    ksp = np.asarray(ksp, complex)
    sens = np.asarray(sens, complex)
    m = np.asarray(mask, bool)
    if m.ndim == 1:
        m = np.repeat(m[:, None], ksp.shape[-1], 1)
    if sens.shape != ksp.shape or m.shape != ksp.shape[1:]:
        raise ValueError(
            f"sense_cg: ksp {ksp.shape}, sens {sens.shape} and mask {np.shape(mask)} do not match as "
            f"[coil, ky, kx], [coil, y, x] and [ky, kx] or [ky]"
        )
    if noise_var is not None and (
        np.ndim(noise_var) > 1
        or np.size(noise_var) not in (1, ksp.shape[0])
        or not np.all(np.isfinite(noise_var))
        or np.any(np.asarray(noise_var) <= 0)
    ):
        raise ValueError(
            f"sense_cg: noise_var of shape {np.shape(noise_var)}; expected one positive variance or one per "
            f"coil ({ksp.shape[0]}): np.real(np.diag(psi)), or 1 for data from prewhiten"
        )
    auto = lamda is None and n_iter is None
    lamda = 0.0 if lamda is None else lamda
    n_iter = 50 if n_iter is None else n_iter
    if not np.any(ksp * m):  # no data (empty slice): zeros, not 0/0
        return np.zeros(ksp.shape[1:], complex)
    for name, v in (
        ("ky", m.any(axis=1)),
        ("kx", m.any(axis=0)),
    ):  # outer band wider than the largest inner gap
        i = np.flatnonzero(v)
        gap = int(np.diff(i).max()) if i.size > 1 else 1
        band = (
            [f"{a}-{b}" for a, b in ((0, i[0] - 1), (i[-1] + 1, len(v) - 1)) if b - a + 1 >= gap]
            if i.size
            else []
        )
        if band:
            _warn(
                f"sense_cg: {name} lines {' and '.join(band)} of the stored matrix were never sampled: the data do not "
                f"determine the image at that resolution; crop the matrix to the sampled extent, or use "
                f"pocs_partial_fourier for one-sided sampling"
            )
    n_data = sens.shape[0] * int(m.sum())
    n_unknown = int(np.any(sens != 0, axis=0).sum())
    if 0 < n_data <= n_unknown:
        _warn(
            f"sense_cg: {n_data} data (coils x sampled positions) for {n_unknown} unknown voxels: underdetermined, "
            f"the image depends on n_iter and lamda"
        )
    if auto:
        rng = np.random.default_rng(0)
        z = (rng.normal(size=ksp.shape) + 1j * rng.normal(size=ksp.shape)) / np.sqrt(2) * m
        n, x, done, v0 = _risk_first_minimum_per_ring(
            lambda data: _sense_cg_steps(data, m, sens, lamda, n_iter),
            lambda data, v: data - fft2c(sens * v[None]) * m,
            ksp * m,
            z,
            _rings(m),
            noise_var,
        )
        conv = done < n_iter
        _say(
            f"sense_cg: neither lamda nor n_iter given: iterate {n} of {done} has the lowest estimated error and is "
            f"returned (pass n_iter={n} to repeat it; images fitted together, such as echoes, take ONE n_iter for "
            f"all, the median of their printed iterates rounded down, not a stop each; choose lamda or n_iter for "
            f"a study with rank_reconstructions)"
            + (
                ""
                if v0 is None
                else f"; noise variance as stated: {float(np.median(v0)):.3g} (median over the coils)"
                if noise_var is not None
                else f"; residual variance of the outermost ring, taken as the noise variance: {float(np.median(v0)):.3g} (median over "
                f"the coils; pass noise_var when it is known)"
            )
        )
        if n < done:
            return _sense_cg_loop(ksp, m, sens, lamda, n)[0]
    else:
        x, conv = _sense_cg_loop(ksp, m, sens, lamda, n_iter)
    if not conv:
        _warn(
            f"sense_cg: n_iter = {n_iter} reached before convergence: the image depends on n_iter (early stopping "
            f"regularizes); choose n_iter or lamda with rank_reconstructions"
        )
    return x


def pseudo_replica(recon, ksp, psi=None, n_rep=50, seed=0, mask=None, per_component=False):
    """Pseudo-replica noise map (Robson et al., MRM 2008): recon (function k-space [coil, ky, kx] -> image) is run
    on n_rep copies of ksp with added synthetic noise -> per-pixel SD of the reconstruction over the replicas.

    psi: noise covariance [coil, coil] of the k-space samples (None: identity, i.e. prewhitened data); noise is
    added only where the data were sampled: mask [ky], [ky, kx] or [coil, ky, kx] (default: where ksp is not
    zero); seed: random seed. What the SD is: for a magnitude recon the SD of the magnitude; for a complex
    recon (sense_combine, sense_cg) the default is the SD of the complex value, sqrt(2) times one component.
    per_component=True returns the SD of ONE real component, sqrt((var(real) + var(imag)) / 2), for either
    kind: this is the noise_sigma the fit helpers expect and the value that is 1 for an SNR-units image.
    SNR = signal / SD; g = SD_accelerated / (SD_full * sqrt(R)) when the full and accelerated reconstructions
    use the same scaling."""
    rng = np.random.default_rng(seed)
    ksp = np.asarray(ksp, complex)
    C = ksp.shape[0]
    L = np.eye(C) if psi is None else np.linalg.cholesky(psi)
    base = recon(ksp)
    reps = []
    if mask is None:
        mask = np.any(np.abs(ksp) > 0, axis=0)
    elif np.ndim(mask) == 1:  # [ky], as in sense_cg
        mask = np.asarray(mask, bool)[:, None]
    for _ in range(n_rep):
        z = (rng.normal(size=ksp.shape) + 1j * rng.normal(size=ksp.shape)) / np.sqrt(2)
        z = np.tensordot(L, z, axes=(1, 0)) * mask
        reps.append(recon(ksp + z))
    reps = np.array(reps)
    if per_component and np.iscomplexobj(reps):
        return np.sqrt(0.5 * (np.var(reps.real, axis=0) + np.var(reps.imag, axis=0)))
    return np.std(reps - base[None], axis=0)


def coil_maps_from_acs(ksp, acs_mask, eps=1e-3):
    """Smooth coil sensitivity estimate from the calibration region: ksp [coil, ky, kx], acs_mask [ky] or
    [ky, kx] marking calibration samples -> maps [coil, y, x] with sum_c |s_c|^2 = 1, and 0 where the
    calibration image is not above eps times its maximum.

    Images of the Hann-windowed ACS k-space, divided by their root sum of squares, so a SENSE image is in
    RSS-like units and carries the object phase. eps: where that root sum of squares is not above eps times
    its maximum there is no calibration signal to take a sensitivity from and the maps are 0: sense_cg has
    no unknown there, and sense_combine and snr_units_image return 0 (a scaled-down map would make
    sense_combine divide by sum |s|^2 near 0 and return zero-filled noise-free data hundreds of times too
    large in the background). Maps without a value where there is no signal are those of Pruessmann et al.,
    MRM 1999;42:952-962 (restricted to the region of sufficient signal) and the cropped maps of Uecker et
    al., MRM 2014;71:990-1001. Such voxels occur with a noise SD of about 0.8 % of the object magnitude or
    less (simulated acquisitions, noise level as in sense_cg); what the object has there is then missing
    from the image (noise-free data: edge ringing of the sampled extent, 1 % of the image norm), and eps=0
    keeps a map of norm 1 at every voxel. Estimate ONCE (first echo or volume) and reuse the maps for all
    echoes. The maps are fitted to the same data, so they absorb part of the noise of the ACS region. Use
    ESPIRiT (BART/SigPy) when available; this is a dependable numpy fallback for CG-SENSE."""
    k = np.asarray(ksp, complex)
    m = np.asarray(acs_mask, bool)
    if m.ndim == 1:
        m = np.repeat(m[:, None], k.shape[-1], 1)
    rows = np.flatnonzero(m.any(1))
    cols = np.flatnonzero(m.any(0))
    w = np.zeros(m.shape)
    w[np.ix_(rows, cols)] = np.outer(
        np.hanning(len(rows) + 2)[1:-1], np.hanning(len(cols) + 2)[1:-1]
    )
    low = ifft2c(k * (w * m)[None])
    r = np.sqrt(np.sum(np.abs(low) ** 2, 0))
    keep = r > eps * r.max()
    return np.where(keep[None], low / np.where(keep, r, 1.0)[None], 0)


# ------------------------------------------------------------------ evaluation
def rank_reconstructions(
    candidates,
    truth,
    sens,
    mask,
    psi=None,
    n_rep=3,
    seed=0,
    region=None,
    noise_scale=1.0,
    metric=None,
    regions=None,
    match=None,
):
    """Choose a reconstruction (method, lamda, iterations) by its error on SIMULATED data with your sampling and
    your noise: candidates (dict name -> function(ksp [coil, ky, kx]) -> image [y, x]) -> list of
    (mean error, name), best first.

    Not by data consistency: an exactly data-consistent result keeps all the noise. truth: complex or magnitude
    image [y, x] in the units of the data (a phantom with structures of the size of your endpoint regions, or a
    high-SNR reference); sens: coil maps [coil, y, x] used to simulate; mask: sampled positions [ky, kx] or
    [ky]; psi: noise covariance [coil, coil] (None: identity, prewhitened data) times noise_scale (SD factor);
    n_rep noise draws from seed. Default error: NRMSE with a scale fit, magnitudes, inside region (bool
    [y, x]): it does not see a shrunken image. When the endpoint is a parameter map or a region mean (R2*, T2,
    PDFF, ROI means), pass metric(recon, truth) -> error of THAT endpoint: the best image NRMSE is often not
    the best endpoint.
    regions: integer label map [y, x] (0: no region). The return value is then a list of dicts, best first:
    name, error, scale (mean fitted a of a |recon| ~ |truth|; None with metric=), region_bias {label: mean
    |recon| / mean |truth| - 1 in a NOISE-FREE pass, i.e. what the regularization costs} and region_sd {label:
    SD of that ratio over the n_rep noisy replicas}. Noise averages out in a region mean and bias does not, so
    a candidate that wins on voxel error can lose on region means: report the bias with the mean.
    match: measured k-space [coil, ky, kx]: truth is rescaled so that the simulated energy on the sampled
    positions equals the energy of match minus the expected noise energy; the simulation then has the SNR of
    the data whatever the units of truth (lamda of sense_cg acts relative to sum_c |sens|^2 = 1 and the data).
    Warns when the fitted scale of the best candidate departs from 1 by more than two standard errors over the
    replicas (the image is shrunk or inflated by that factor and so is every region mean)."""
    rng = np.random.default_rng(seed)
    s = np.asarray(sens, complex)
    C = s.shape[0]
    m = np.asarray(mask, bool)
    if m.ndim == 1:
        m = np.repeat(m[:, None], s.shape[-1], 1)
    L = np.eye(C) if psi is None else np.linalg.cholesky(psi)
    clean = fft2c(s * np.asarray(truth)[None]) * m[None]
    if match is not None:
        e_data = float(np.sum(np.abs(np.asarray(match) * m[None]) ** 2)) - noise_scale**2 * float(
            np.real(np.trace(L @ L.conj().T))
        ) * int(m.sum())
        if e_data <= 0 or not np.any(clean):
            raise ValueError(
                "rank_reconstructions: the energy of match on the sampled positions is not above the noise energy "
                "given by psi and noise_scale (or truth is zero): nothing to match"
            )
        g = np.sqrt(e_data / float(np.sum(np.abs(clean) ** 2)))
        truth = np.asarray(truth) * g
        clean = clean * g
    reg = np.ones(m.shape, bool) if region is None else np.asarray(region, bool)
    lab = None if regions is None else np.asarray(regions)
    ids = [] if lab is None else [int(v) for v in np.unique(lab) if v != 0]
    scores = {k: [] for k in candidates}
    scales = {k: [] for k in candidates}
    means = {k: [] for k in candidates}
    for _ in range(n_rep):
        z = (rng.normal(size=clean.shape) + 1j * rng.normal(size=clean.shape)) / np.sqrt(2)
        y = clean + noise_scale * np.tensordot(L, z, axes=(1, 0)) * m[None]
        for k, f in candidates.items():
            rec = f(y)
            if metric is not None:
                scores[k].append(float(metric(rec, truth)))
            else:
                e, a = nrmse(np.abs(truth), np.abs(rec), reg)
                scores[k].append(e)
                scales[k].append(float(np.real(a)))
            means[k].append([float(np.mean(np.abs(rec)[lab == i])) for i in ids])
    ranked = sorted((float(np.mean(v)), k) for k, v in scores.items())
    if metric is None and ranked:
        a = np.array(scales[ranked[0][1]])
        se = (
            float(np.std(a, ddof=1) / np.sqrt(len(a)))
            if len(a) > 1
            else (0.0 if noise_scale == 0 else None)
        )
        if se is not None and abs(a.mean() - 1) > max(2 * se, 1e-9):
            _warn(
                f"rank_reconstructions: the best candidate '{ranked[0][1]}' needs a fitted scale of {a.mean():.4g} (standard "
                f"error {se:.2g}): its image is {'smaller' if a.mean() > 1 else 'larger'} than the truth by that factor, and so "
                f"is every region mean; the default error does not see it (regions= gives the bias of each region mean, "
                f"metric= ranks by your endpoint)"
            )
    if lab is None:
        return ranked
    out = []
    tm = np.array([float(np.mean(np.abs(truth)[lab == i])) for i in ids])
    for e, k in ranked:
        rec0 = np.abs(candidates[k](clean))
        ratio = np.array(means[k]) / tm
        out.append(
            {
                "name": k,
                "error": e,
                "scale": float(np.mean(scales[k])) if scales[k] else None,
                "region_bias": {
                    i: float(np.mean(rec0[lab == i]) / tm[j] - 1) for j, i in enumerate(ids)
                },
                "region_sd": {
                    i: float(np.std(ratio[:, j], ddof=1)) if len(ratio) > 1 else float("nan")
                    for j, i in enumerate(ids)
                },
            }
        )
    return out


def nrmse(ref, img, mask=None, fit_scale=True):
    """Normalized RMSE ||a*img - ref|| / ||ref|| inside mask -> (error, a): a TUPLE, the error is element [0].

    a is the least-squares scale (fit_scale=True) or 1 (fit_scale=False); with the fit, a shrunken or
    mis-scaled image scores like the right one, so report which one you used. ref, img: arrays of one shape;
    mask: bool of that shape (default everywhere). Compare magnitude images as magnitudes (np.abs)."""
    ref = np.asarray(ref)
    img = np.asarray(img)
    m = np.ones(ref.shape, bool) if mask is None else np.asarray(mask, bool)
    r, x = ref[m], img[m]
    a = (np.vdot(x, r) / np.vdot(x, x)) if fit_scale else 1.0
    if np.isrealobj(ref) and np.isrealobj(img):
        a = np.real(a)
    return float(np.linalg.norm(a * x - r) / np.linalg.norm(r)), a


if __name__ == "__main__":
    import sys as _sys

    if "--recon-check" in _sys.argv:
        _a = _sys.argv[_sys.argv.index("--recon-check") + 1 :]

        def _opt(key):
            return _a[_a.index(key) + 1] if key in _a else None

        try:
            _res = recon_check(
                np.load(_a[0]),
                np.load(_a[1]),
                region=None if _opt("--region") is None else np.load(_opt("--region")),
                reference=None if _opt("--reference") is None else np.load(_opt("--reference")),
                min_corr=None if _opt("--min-corr") is None else float(_opt("--min-corr")),
                scale_tol=None if _opt("--scale-tol") is None else float(_opt("--scale-tol")),
            )
        except (IndexError, OSError, ValueError) as _e:
            print(
                f"FAIL recon check: {type(_e).__name__}: {_e} (usage: --recon-check image.npy truth.npy [--reference reference.npy] "
                f"[--region mask.npy] [--min-corr x] [--scale-tol x]; 2-D arrays [y, x]; FAIL: error above that of the "
                f"reference, WARN: equal to it)"
            )
            _sys.exit(1)
        _sys.exit(0 if _res["ok"] else 1)
    print(__doc__)
