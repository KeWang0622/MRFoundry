"""MRFoundry non-Cartesian and off-resonance reconstruction helpers (numpy; nufft_least_squares needs SigPy).
Conventions: signal model s(k) = sum_r m(r) exp(-2 pi i k.r), a plain sum (no 1/sqrt(N): cartesian_image
inverts it; fft2c/ifft2c of mrfoundry_rawrecon are orthonormal and differ by sqrt(ny nx)). Images are [y, x]
with r = (index - n//2) * fov / n, so the k-space sample at index n//2 is k = 0. Trajectories kxy have the
last axis (kx, ky) in cycles/m (1/m, NOT rad/m, NOT grid units), fov_m is in metres, times are in seconds
from the excitation centre. Off-resonance: exp(phase_sign 2 pi i f t) with f in Hz; state phase_sign in
every call. Helpers raise ValueError on input that cannot be in these units and call warnings.warn when a
result depends on a choice the data do not settle. Tested with numpy 2.x and sigpy 0.1.27 against a direct DFT.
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


def _check_units(name, kxy, fov_m, shape, t_s=None, check_units=True, forward=False):
    """Error for coordinates that cannot be cycles/m with fov in m, or times that cannot be seconds; warning
    for a k range far below the matrix. forward: a forward model may be asked for a few low-k samples."""
    if not check_units:
        return
    k = np.asarray(kxy, float)
    n = max(shape)
    g = float(np.abs(k).max()) * float(np.max(fov_m)) if k.size else 0.0
    if g > 2.0 * n or (g < 1.0 and not forward):
        raise ValueError(
            f"{name}: the samples reach max |k| * fov = {g:.3g} cycles per field of view; a {tuple(shape)} "
            f"matrix resolves {n / 2:g}. kxy must be in cycles/m (not rad/m, 1/mm or grid units) and "
            f"fov_m in metres (check_units=False to override)"
        )
    if g < n / 4.0:
        _warn(
            f"{name}: the samples reach {g:.3g} cycles per field of view, the {tuple(shape)} matrix resolves "
            f"{n / 2:g}: low-resolution data, or kxy is not in cycles/m (grid units, 1/mm?) or fov_m not in metres",
            2,
        )
    if t_s is not None and np.size(t_s) and float(np.max(np.abs(t_s))) > 1.0:
        raise ValueError(
            f"{name}: sample times up to {float(np.max(np.abs(t_s))):.3g}: t_s must be in seconds from the "
            f"excitation centre (check_units=False to override)"
        )


def _risk_first_minimum_one_variance(run, resid, y, z, sel):
    """Number of CG iterations at the first minimum of an estimate of the squared image error (unbiased up
    to a constant for a known noise variance; here the variance is read from the residuals)
    -> (n, image of the full run, iterations of the full run); n is that of the full run when stopping
    earlier is not estimated to help (data fitted to rounding, fewer than two iterations, or the estimated
    error at the first minimum is not below that of the full run).

    run(data, each) runs the CG from zero and calls each(x) after every iteration (True ends the run);
    resid(data, x) is the data-space residual; z: unit-variance complex noise at the samples; sel: the outer
    half of the samples. With x_K the last iterate for y, n_K that for z and x'_k the iterates for y + eps z,
    risk_k = ||x'_k - x_K||^2 + 2 s2 Re<n_K, (x'_k - x_k) / eps> + const (projected GSURE, Eldar, IEEE Trans.
    Signal Process. 2009, with the Monte-Carlo divergence of Ramani et al., IEEE Trans. Image Process. 2008;
    used for the number of iterations by Giryes et al., Appl. Comput. Harmon. Anal. 2011),
    risk_K = 2 s2 ||n_K||^2, and s2 = ||resid(y)||^2 / ||resid(z)||^2 over sel (noise variance; the pure-noise
    run supplies the degrees of freedom)."""
    xz = run(z, None)
    c = []
    x = run(y, lambda v: c.append(np.vdot(xz, v)))
    d = resid(y, x)
    if len(c) < 2 or np.vdot(d, d).real <= np.finfo(float).eps * np.vdot(y, y).real:
        return len(c), x, len(c)
    dz = resid(z, xz)
    s2 = float(
        np.sum(np.abs(d[..., sel]) ** 2) / max(float(np.sum(np.abs(dz[..., sel]) ** 2)), 1e-300)
    )
    eps = 0.01 * np.sqrt(s2)
    st = [0, None]

    def watch(v):
        if st[0] >= len(c):
            return True
        risk = (
            float(np.sum(np.abs(v - x) ** 2))
            + 2 * s2 * float(np.real(np.vdot(xz, v) - c[st[0]])) / eps
        )
        if st[1] is not None and risk > st[1]:
            return True
        st[0] += 1
        st[1] = risk
        return False

    run(y + eps * z, watch)
    if st[1] is None or st[1] >= 2 * s2 * float(np.vdot(xz, xz).real):
        return len(c), x, len(c)
    return st[0], x, len(c)


def cartesian_image(kspace):
    """Centred inverse FFT over the last two axes in numpy's scaling (inverse of the plain sum of direct_dft on
    the full grid): kspace [..., ky, kx] -> image [..., y, x].

    kspace[..., j, i] must hold the sample at ky = (j - ny//2)/fov, kx = (i - nx//2)/fov. ifft2c of
    mrfoundry_rawrecon (orthonormal) is this result times sqrt(ny nx)."""
    ny, nx = kspace.shape[-2:]
    return np.fft.fftshift(
        np.fft.ifft2(np.fft.ifftshift(kspace, axes=(-2, -1)), axes=(-2, -1)), axes=(-2, -1)
    )


def direct_dft(image, kxy_cycles_per_m, fov_m, check_units=True):
    """Exact forward model for checks, s(k) = sum_r m(r) exp(-2 pi i k.r) as a plain sum: image [y, x]
    -> complex samples with the shape of kxy_cycles_per_m[..., 0].

    kxy_cycles_per_m: [..., 2] with last axis (kx, ky) in cycles/m; fov_m: field of view in metres (square);
    voxel positions (index - n//2) * fov_m / n. check_units: raise when max |k| * fov_m is above 2 n cycles
    per field of view (rad/m, fov in mm or cm; n the larger matrix size), warn below n/4 (grid units and 1/mm
    look like this); the reconstruction helpers also raise below 1 (no image can come from such samples)."""
    ny, nx = image.shape
    _check_units("direct_dft", kxy_cycles_per_m, fov_m, (ny, nx), None, check_units, True)
    x = (np.arange(nx) - nx // 2) * fov_m / nx
    y = (np.arange(ny) - ny // 2) * fov_m / ny
    yy, xx = np.meshgrid(y, x, indexing="ij")
    k = np.asarray(kxy_cycles_per_m).reshape(-1, 2)
    out = np.empty(len(k), complex)
    for s in range(0, len(k), 256):
        c = k[s : s + 256]
        out[s : s + 256] = (
            np.exp(-2j * np.pi * (c[:, :1] * xx.ravel() + c[:, 1:] * yy.ravel())) @ image.ravel()
        )
    return out.reshape(np.shape(kxy_cycles_per_m)[:-1])


def kspace_support(kxy_cycles_per_m, fov_m, shape):
    """Which cells of the k-space grid of an image the samples reach: kxy_cycles_per_m [..., (kx, ky)]
    -> dict(unsampled_fraction, largest_gap_cells, n_samples, n_cells).

    fov_m in metres, shape (ny, nx). A grid cell (integer cycles per field of view, k = 0 at index n//2) counts
    as sampled when a sample lies within half a cell of it in both axes; samples beyond the grid wrap, as in
    the discrete model. unsampled_fraction: share of the ny*nx cells without a sample. The image modes of those
    cells are not determined by the data: a least-squares solve fills them from lamda and the iteration count.
    Radial and spiral sampling leave the corners out (1 - pi/4 = 0.21 of a square grid); more means angular
    or radial undersampling. largest_gap_cells: the largest distance (cells, the larger of the two axes) from
    an unsampled cell to the nearest sampled one. Why cells: the sampling theorem for a field of view asks for
    neighbouring samples at most 1/FOV apart, one per grid cell, which a full radial data set of an N x N image
    meets with pi/2 x N spokes (Bernstein MA, King KF, Zhou XJ, Handbook of MRI Pulse Sequences, Elsevier 2004,
    projection acquisition); cells without a sample span directions the data do not determine (the null space
    of the sampled Fourier operator). The helper returns numbers only, no verdict."""
    ny, nx = shape
    g = np.asarray(kxy_cycles_per_m, float).reshape(-1, 2) * fov_m
    occ = np.zeros((ny, nx), bool)
    occ[
        (np.rint(g[:, 1]).astype(int) + ny // 2) % ny, (np.rint(g[:, 0]).astype(int) + nx // 2) % nx
    ] = True
    gap, grown = 0, occ
    while occ.any() and not grown.all():
        a = grown.copy()
        a[1:] |= grown[:-1]
        a[:-1] |= grown[1:]
        b = a.copy()
        b[:, 1:] |= a[:, :-1]
        b[:, :-1] |= a[:, 1:]
        grown = b
        gap += 1
    return {
        "unsampled_fraction": float(1.0 - occ.mean()),
        "largest_gap_cells": int(gap),
        "n_samples": int(len(g)),
        "n_cells": int(ny * nx),
    }


def nufft_least_squares(
    samples,
    kxy_cycles_per_m,
    fov_m,
    shape,
    lamda=None,
    max_iter=None,
    weights=None,
    check_units=True,
):
    """Non-Cartesian least-squares reconstruction with SigPy (NUFFT + conjugate gradient): samples [...]
    -> (image [y, x] in the direct_dft scaling, relative data residual): a TUPLE.

    kxy_cycles_per_m: [..., 2], last axis (kx, ky), cycles/m, same leading shape as samples; fov_m in metres;
    shape (ny, nx). (SigPy wants grid units ordered like the image axes: coord = kxy[..., [1, 0]] * fov_m.)
    lamda: ABSOLUTE Tikhonov weight on SigPy's orthonormally scaled NUFFT (1e-5 when omitted); max_iter (200
    when omitted); weights: density weights per sample; check_units as in direct_dft. Give lamda or max_iter
    and exactly that problem is solved. Give NEITHER and the iterate with the lowest estimated error is
    returned (200 nearly unregularized iterations amplify noise wherever the samples leave grid cells empty):
    the choice is the first minimum of a risk estimate from a pure-noise run and a run on slightly
    perturbed data (projected GSURE, Eldar 2009; Monte-Carlo divergence, Ramani et al. 2008), about twice the
    cost; one line names the iteration, pass it as max_iter to repeat the result at the plain cost. The
    estimate rests on one noise draw: with very few spokes it can stop late (13 spokes on 32 x 32: 1 of 20
    simulated runs ended at 1.7 times the error of the best iteration). The data
    residual says nothing about image quality (it is the same for a good and a noise-amplified image).
    Warns about grid cells without a sample (kspace_support) and about a loop that ends at max_iter above its
    tolerance (the image depends on max_iter). Choose lamda on a simulated case with direct_dft."""
    import sigpy as sp

    _check_units("nufft_least_squares", kxy_cycles_per_m, fov_m, shape, None, check_units)
    auto = lamda is None and max_iter is None
    lamda = 1e-5 if lamda is None else lamda
    max_iter = 200 if max_iter is None else max_iter
    coord = np.asarray(kxy_cycles_per_m)[..., [1, 0]] * fov_m
    A = sp.linop.NUFFT(tuple(shape), coord, oversamp=2, width=6)
    if weights is not None:
        W = sp.linop.Multiply(A.oshape, np.sqrt(weights))
        A = W * A
        samples = np.sqrt(weights) * samples
    sup = kspace_support(kxy_cycles_per_m, fov_m, shape)
    if sup["unsampled_fraction"] > 0:
        _warn(
            f"nufft_least_squares: {100 * sup['unsampled_fraction']:.0f} % of the k-space grid cells have no sample "
            f"(largest gap {sup['largest_gap_cells']} cells): those image modes "
            f"are set by lamda and the iteration count, not by the data"
        )
    runs = []

    def run(data, each, iterations=max_iter):
        app = sp.app.LinearLeastSquares(
            A, data, lamda=lamda, max_iter=iterations, tol=1e-10, show_pbar=False
        )
        runs.append((app.alg, app.alg.resid))
        if each is None:
            return app.run()
        while not app.alg.done():
            app.alg.update()
            if each(app.x):
                break
        return app.x

    if auto:
        y = np.asarray(samples)
        rng = np.random.default_rng(0)
        z = (rng.normal(size=y.shape) + 1j * rng.normal(size=y.shape)) / np.sqrt(2)
        if weights is not None:
            z = np.sqrt(weights) * z
        rad = np.hypot(coord[..., 0], coord[..., 1])
        n, img, done = _risk_first_minimum_one_variance(
            run, lambda data, v: data - A(v), y, z, rad >= np.median(rad)
        )
        alg, start = runs[1]  # the full run on the data
        ended = n >= done
        _say(
            f"nufft_least_squares: neither lamda nor max_iter given: iterate {n} of {done} has the lowest estimated error "
            f"and is returned (pass max_iter={n} to repeat it; choose lamda on a simulated case)"
        )
        if n < done:
            img = run(y, None, n)
    else:
        img = run(samples, None)
        (alg, start), ended = runs[0], True
    if ended and alg.iter >= alg.max_iter and alg.resid > max(1e-10, 1e-10 * start):
        _warn(
            f"nufft_least_squares: max_iter = {max_iter} reached with the normal-equation residual above 1e-10 of its "
            f"start: the image depends on max_iter (raise lamda, or choose max_iter on a simulated case)"
        )
    res = float(np.linalg.norm(A(img) - samples) / np.linalg.norm(samples))
    # SigPy's NUFFT is orthonormally scaled (1/sqrt(n_pixels)); rescale to the direct-sum model above.
    return img / np.sqrt(np.prod(shape)), res


def offres_encoding(
    kxy_cycles_per_m, t_s, fieldmap_hz, fov_m, phase_sign=-1, dtype=np.complex64, check_units=True
):
    """Explicit encoding matrix with off-resonance, E[s, r] = exp(-2 pi i k_s.r) exp(phase_sign 2 pi i f(r) t_s):
    -> E [Ns, ny*nx] (samples = E @ image.ravel(), plain-sum scaling of direct_dft).

    kxy_cycles_per_m: [Ns, 2] (kx, ky) in cycles/m; t_s: [Ns] time of each sample in SECONDS from the excitation
    centre (t = 0 where the field-map phase is its intercept: the echo-time origin, NOT the start of the readout);
    fieldmap_hz: f [ny, nx] in Hz on the image grid, finite everywhere (set it to 0 or smooth_field it where
    there is no signal: NaN raises); fov_m in metres. phase_sign: +1 when a spin at f > 0 carries
    exp(+i 2 pi f t) in the data, which is the convention of a map taken from the image phase of the same
    system, phase(TE) = phi0 + 2 pi f TE (fieldmap_multiecho of mri-hardware): pass phase_sign=+1 for such a
    map. -1 (the default of earlier releases) is for a map of the opposite sign. State it in every call and
    confirm it on a simulated point. dtype of E (complex64: 8 bytes per entry; Ns x ny x nx entries, limit
    6e7; beyond that use time segmentation). check_units: as in direct_dft, and |t_s| <= 1 s."""
    f = np.asarray(fieldmap_hz, float)
    ny, nx = f.shape
    _check_units("offres_encoding", kxy_cycles_per_m, fov_m, (ny, nx), t_s, check_units)
    if not np.all(np.isfinite(f)):
        raise ValueError(
            f"offres_encoding: fieldmap_hz has {int((~np.isfinite(f)).sum())} NaN or inf values: set the map to 0 "
            f"where there is no signal, or pass it through smooth_field with magnitude^2 weights"
        )
    x = (np.arange(nx) - nx // 2) * fov_m / nx
    y = (np.arange(ny) - ny // 2) * fov_m / ny
    yy, xx = np.meshgrid(y, x, indexing="ij")
    k = np.asarray(kxy_cycles_per_m, float).reshape(-1, 2)
    t = np.asarray(t_s, float).reshape(-1)
    if len(t) != len(k):
        raise ValueError("one time per k-space sample is needed")
    if len(k) * f.size > 6e7:
        raise MemoryError(
            f"{len(k)} x {f.size} entries: use time segmentation or a NUFFT-based model"
        )
    E = np.empty((len(k), f.size), dtype)
    for s in range(0, len(k), 512):
        ph = (
            -2 * np.pi * (k[s : s + 512, :1] * xx.ravel() + k[s : s + 512, 1:] * yy.ravel())
            + phase_sign * 2 * np.pi * t[s : s + 512, None] * f.ravel()
        )
        E[s : s + 512] = np.exp(1j * ph)
    return E


def offres_least_squares(
    samples,
    kxy_cycles_per_m,
    t_s,
    fieldmap_hz,
    fov_m,
    phase_sign=-1,
    lamda=1e-3,
    n_iter=100,
    tol=1e-6,
    weights=None,
    check_units=True,
):
    """Off-resonance-corrected non-Cartesian reconstruction, CG on (E^H W E + lamda s I) x = E^H W y with the
    exact encoding of offres_encoding: samples [Ns] -> (image [ny, nx] in the direct_dft scaling, relative
    data residual): a TUPLE.

    Model: s(t) = sum_r m(r) exp(-2 pi i k(t).r) exp(phase_sign 2 pi i f(r) t). kxy_cycles_per_m [Ns, 2]
    (kx, ky) in cycles/m; t_s [Ns] seconds from the excitation centre (the echo-time origin of the field
    map, not the start of the readout); fieldmap_hz [ny, nx] in Hz, finite; fov_m in metres.
    phase_sign: pass it in every call. A field map from the image phase of the same system
    (phase(TE) = phi0 + 2 pi f TE, fieldmap_multiecho of mri-hardware) needs phase_sign=+1; the default -1 is
    kept from earlier releases and is right only for a map of the opposite sign. The wrong sign doubles the
    blur and the returned residual does not show it: compare with the reconstruction for fieldmap_hz * 0.
    lamda: Tikhonov weight relative to s = mean diagonal of E^H W E; n_iter, tol: CG stops at n_iter or when
    the normal-equation residual falls below tol of its start (warns when n_iter ends it: the image still
    depends on n_iter); weights [Ns]: density weights W; check_units as in offres_encoding. Choose lamda by
    simulated error, not by the residual alone. E is stored as complex64 (Ns x ny x nx entries, limit 6e7)."""
    E = offres_encoding(
        kxy_cycles_per_m, t_s, fieldmap_hz, fov_m, phase_sign, check_units=check_units
    )
    y = np.asarray(samples, complex).reshape(-1)
    w = np.ones(len(y)) if weights is None else np.asarray(weights, float).reshape(-1)
    b = E.conj().T @ (w * y)
    scale = float(np.mean(w) * E.shape[0])
    lam = lamda * scale

    def A(v):
        return E.conj().T @ (w * (E @ v)) + lam * v

    x = np.zeros(E.shape[1], complex)
    r = b - A(x)
    p = r.copy()
    rs = np.vdot(r, r).real
    b2 = np.vdot(b, b).real
    done = False
    for _ in range(n_iter):
        Ap = A(p)
        al = rs / np.vdot(p, Ap).real
        x = x + al * p
        r = r - al * Ap
        rn = np.vdot(r, r).real
        if rn < tol**2 * b2:
            done = True
            break
        p = r + (rn / rs) * p
        rs = rn
    if not done:
        _warn(
            f"offres_least_squares: n_iter = {n_iter} reached with the normal-equation residual above tol = {tol:g} of "
            f"its start: the image still depends on n_iter (raise n_iter or lamda)"
        )
    res = float(np.linalg.norm(E @ x - y) / np.linalg.norm(y))
    return x.reshape(np.shape(fieldmap_hz)), res


def smooth_field(values, weights, sigma_vox, order=1):
    """Weighted Gaussian smoothing of a field map by normalized convolution (Knutsson & Westin 1993):
    values [ny, nx] (Hz) with weights [ny, nx] >= 0 -> smoothed map [ny, nx], finite everywhere.

    sigma_vox: Gaussian SD in voxels. order=1 (default) fits a local plane a + b x + c y with weights
    w(r') G(r - r'), so a linear field is kept exactly, also at object edges and across empty voxels (order=0,
    the plain weighted mean, pulls edge values toward the interior). Use magnitude^2 or a mask as weights;
    values where the weight is 0 are ignored (NaN allowed there; NaN at a positive weight raises) and the
    result extrapolates into the background (0 far from any weight). Choose sigma_vox (about 0.5-1.5 voxels for
    two-echo maps) by simulated error of the final image or endpoint."""
    from numpy.fft import fft2, ifft2

    v = np.asarray(values, float)
    w = np.asarray(weights, float)
    ny, nx = v.shape
    p = int(3 * sigma_vox) + 1
    w = np.where(np.isfinite(w), w, 0.0)
    if not np.all(np.isfinite(v[w > 0])):
        raise ValueError("smooth_field: NaN or inf in values where the weight is positive")
    v = np.where(w > 0, v, 0.0)
    sh = (ny + 2 * p, nx + 2 * p)
    gy = np.exp(-0.5 * (np.fft.fftfreq(sh[0]) * sh[0] / sigma_vox) ** 2)
    gx = np.exp(-0.5 * (np.fft.fftfreq(sh[1]) * sh[1] / sigma_vox) ** 2)
    K = fft2(np.outer(gy, gx))

    def conv(a):
        z = np.zeros(sh)
        z[p : p + ny, p : p + nx] = a
        return np.real(ifft2(fft2(z) * K))[p : p + ny, p : p + nx]

    if order == 0:
        return conv(w * v) / np.maximum(conv(w), 1e-12 * max(w.max(), 1e-30))
    yy, xx = np.mgrid[0:ny, 0:nx].astype(float)
    basis = [np.ones_like(v), xx, yy]
    G = np.empty((ny, nx, 3, 3))
    r = np.empty((ny, nx, 3))
    for i in range(3):
        r[..., i] = conv(w * v * basis[i])
        for j in range(i, 3):
            G[..., i, j] = G[..., j, i] = conv(w * basis[i] * basis[j])
    reach = G[..., 0, 0]  # conv(w): the weight within reach of each voxel
    G = G + 1e-9 * np.max(reach) * np.eye(3)
    coef = np.linalg.solve(G, r[..., None])[..., 0]
    out = coef[..., 0] + coef[..., 1] * xx + coef[..., 2] * yy
    out[reach < 1e-6 * max(reach.max(), 1e-30)] = 0.0
    return out


def field_smoothing_residual(values, smoothed, noise_hz, patch_vox, weights=None):
    """Did the smoothing remove real field? Block means of values - smoothed in units of their standard error
    -> dict(z [ny // patch_vox, nx // patch_vox], max_abs_z, z_limit, flagged, n_patches).

    values, smoothed: field maps [ny, nx] in Hz before and after smooth_field; noise_hz: noise SD of values per
    voxel, scalar or [ny, nx] (two-echo map: sqrt(sd_1^2 + sd_2^2) / (2 pi dTE) with the phase SD of an echo
    sd_e = noise_sigma / magnitude_e); patch_vox: edge of the blocks in voxels, the size of the smallest field
    feature you need (no default; voxels beyond the last whole block are left out); weights: voxels with
    weight 0 are left out. If the smoothing removed only noise, the mean residual of a block of N voxels has
    expectation 0 and an SD of at most noise_hz / sqrt(N) (a symmetric smoother with gains in [0, 1], such as a
    Gaussian), so z = mean / (noise_hz / sqrt(N)) stays inside the two-sided 5 % limit for the largest of M
    standard normal values, z_limit = quantile(1 - 0.025 / M) (Bonferroni). flagged: max |z| exceeds z_limit,
    the residual of that block is larger than noise explains, so the smoothing took out real field there (the
    discrepancy principle applied per block; Morozov, Soviet Math. Dokl. 1966;7:414-417): lower sigma_vox.
    A pass does not show that the smoothing is strong enough: choose it by the simulated error of the endpoint."""
    from statistics import NormalDist

    v = np.asarray(values, float)
    s = np.asarray(smoothed, float)
    p = int(patch_vox)
    ny, nx = v.shape
    w = np.ones(v.shape, bool) if weights is None else np.asarray(weights) > 0
    sd = np.broadcast_to(np.asarray(noise_hz, float), v.shape)
    if s.shape != v.shape or w.shape != v.shape or p < 1 or p > min(ny, nx):
        raise ValueError(
            f"field_smoothing_residual: values {v.shape}, smoothed {s.shape}, weights {w.shape} must be one "
            f"[ny, nx] shape and patch_vox between 1 and {min(ny, nx)}"
        )
    if not (np.all(np.isfinite(v[w])) and np.all(np.isfinite(s[w])) and np.all(sd[w] > 0)):
        raise ValueError(
            "field_smoothing_residual: values and smoothed must be finite and noise_hz positive where the weight is positive"
        )
    by, bx = ny // p, nx // p

    def blk(a):
        """Sum of a over each whole block of p x p voxels: [by, bx]."""
        return a[: by * p, : bx * p].reshape(by, p, bx, p).sum(axis=(1, 3))

    n = blk(w.astype(float))
    var = blk(np.where(w, sd**2, 0.0))
    z = np.where(n > 0, blk(np.where(w, v - s, 0.0)) / np.sqrt(np.maximum(var, 1e-300)), np.nan)
    M = int((n > 0).sum())
    lim = float(NormalDist().inv_cdf(1 - 0.025 / max(M, 1)))
    top = float(np.nanmax(np.abs(z))) if M else 0.0
    return {"z": z, "max_abs_z": top, "z_limit": lim, "flagged": bool(top > lim), "n_patches": M}
