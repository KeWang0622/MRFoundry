"""MRFoundry QSM helpers (numpy only; test: python test_qsm_lib.py).

Conventions: volumes are [i, j, k] in ARRAY axis order and multi-echo data [i, j, k, echo] (echo axis LAST;
fatwater_lib keeps it first); te in seconds; phase in radians with phase(TE) = phase0 + 2 pi f TE (negate the phase
for the opposite sign); fields in Hz; chi in ppm; b0_T in tesla (or imaging_frequency_mhz); voxel_size_mm along the
array axes (anisotropic is fine); b0_dir = B0 in ARRAY-axis components (b0_dir_from_affine(affine); (0, 0, 1) only
for an untilted axial volume). f = gamma_bar B0 1e-6 (d * chi) with D(k) = 1/3 - (k.b)^2/|k|^2, k in cycles/mm.
Chain (run_pipeline; each step validated in the test): phase_rad = stored x scale with the documented sign ->
multiecho_field_hz (phase0 removed, unwrapped) -> pdf_background (strong air/sinus fields; vsharp is faster and
weaker) -> invert_cg_l2 (invert_tkd as an independent check) -> reference_to_roi (e.g. ventricular CSF = 0) ->
roi_means. The chi step of an object comes back low by a factor that depends on object and mask size (numbers in
invert_cg_l2); the factor for your geometry is the "chi scale" the self-test prints.
Self-test of the chain with YOUR acquisition on a synthetic head (a PASS or FAIL line for the local field and for
the phase misfit, the chi scale without a verdict, verdict last, exit status 1 on FAIL; a grid above 200000 voxels
is cropped and the output says so, --max-voxels N changes that):
python qsm_lib.py --selftest --shape NI NJ NK --voxel VI VJ VK --b0-dir BI BJ BK --b0 TESLA --te TE1 TE2 ... (seconds)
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

GAMMA_BAR_1H = 42.577478518e6  # Hz/T


def _pad(a, shape):
    out = np.zeros(shape, dtype=a.dtype)
    out[tuple(slice(0, n) for n in a.shape)] = a
    return out


def _crop(a, shape):
    return a[tuple(slice(0, n) for n in shape)]


def _convolve(x, kernel_k):
    """Real part of x convolved with the kernel that kernel_k is the FFT of (circular, on the grid of x)."""
    return np.real(np.fft.ifftn(kernel_k * np.fft.fftn(x)))


def _b0_tesla(b0_T, b0_t, imaging_frequency_mhz, gamma_bar, who):
    """Field strength in tesla from exactly one of b0_T (alias b0_t) and imaging_frequency_mhz; 0 to 25 T only."""
    if sum(v is not None for v in (b0_T, b0_t, imaging_frequency_mhz)) != 1:
        raise ValueError(
            f"{who}: give exactly one of b0_T (tesla; alias b0_t) and imaging_frequency_mhz"
        )
    b0 = (
        imaging_frequency_mhz * 1e6 / gamma_bar
        if imaging_frequency_mhz is not None
        else (b0_T if b0_T is not None else b0_t)
    )
    if not 0 < b0 <= 25:
        given = (
            f"imaging_frequency_mhz = {imaging_frequency_mhz:g}"
            if imaging_frequency_mhz is not None
            else f"b0_T = {b0:g}"
        )
        raise ValueError(
            f"{who}: {given} is outside 0 to 25 tesla; b0_T is in tesla, the imaging frequency in MHz goes "
            f"into imaging_frequency_mhz"
        )
    return b0


def _echo_times(te, arrays, who):
    """te as a float array after the unit and layout checks shared by the multi-echo helpers."""
    te = np.asarray(te, float)
    if te.ndim != 1 or te.size < 2:
        raise ValueError(f"{who}: te must hold at least 2 echo times in seconds")
    if te.max() > 1:
        raise ValueError(
            f"{who}: te must be in seconds; the largest value {te.max():g} is above 1 s, which no "
            f"gradient-echo train reaches (milliseconds?)"
        )
    for a in arrays:
        if np.ndim(a) < 2 or np.shape(a)[-1] != te.size:
            raise ValueError(
                f"{who}: magnitude and phase_rad must be [i, j, k, echo] with the echo axis LAST and "
                f"len(te) = {te.size} echoes; got shape {np.shape(a)} (echoes first: np.moveaxis(x, 0, -1))"
            )
    return te


def _check_voxel_mm(voxel_size_mm, who):
    v = np.asarray(voxel_size_mm, float)
    if np.any(v < 0.02) or np.any(v > 20):
        warnings.warn(
            f"{who}: voxel_size_mm = {tuple(float(x) for x in v.ravel())} is outside 0.02 to 20 mm; the unit "
            f"is millimetres (mm)",
            stacklevel=3,
        )


def padded_shape(shape, factor=1.5):
    """Even grid size (tuple) of at least factor x shape for FFT convolutions; the zero padding keeps dipole fields
    from wrapping around."""
    return tuple(int(2 * np.ceil(n * factor / 2)) for n in shape)


def kspace_grid(shape, voxel_size_mm):
    """k coordinates in cycles/mm on an FFT grid of shape with voxel_size_mm: a list of arrays, one per array axis."""
    return np.meshgrid(
        *[np.fft.fftfreq(n, d=v) for n, v in zip(shape, voxel_size_mm)], indexing="ij"
    )


def b0_dir_from_affine(affine, b0_world=(0.0, 0.0, 1.0)):
    """B0 in ARRAY-axis components (unit 3-vector: the b0_dir of every helper here) from the image affine.
    affine: 4x4 or 3x3 matrix from array indices (i, j, k) to world coordinates (NIfTI sform/qform, RAS+; a DICOM
    LPS+ affine gives the same kernel). b0_world: B0 in that world frame; (0, 0, 1) is the bore axis of a
    horizontal-field scanner (patient z in NIfTI and DICOM for head- or feet-first positions); a vertical-field
    magnet with a supine patient has (0, 1, 0). The sign of B0 does not matter (the kernel is even in b0_dir).
    Computed as R^T b0_world with R the column-normalized 3x3 part (the direction cosines of the array axes), then
    normalized. Warns when the array axes are not orthogonal (|cosine| above 1e-3, three orders above the round-off
    of stored direction cosines): a sheared grid is outside the FFT kernel model."""
    A = np.asarray(affine, float)[:3, :3]
    if A.shape != (3, 3):
        raise ValueError(
            f"b0_dir_from_affine: affine must be 4x4 or 3x3, got shape {np.shape(affine)}"
        )
    R = A / np.linalg.norm(A, axis=0, keepdims=True)
    skew = np.abs(R.T @ R - np.eye(3)).max()
    if skew > 1e-3:
        warnings.warn(
            f"b0_dir_from_affine: the array axes are not orthogonal (largest cosine between two axes "
            f"{skew:.3g}); the dipole kernel assumes an orthogonal grid",
            stacklevel=2,
        )
    b = R.T @ np.asarray(b0_world, float)
    return b / np.linalg.norm(b)


def dipole_kernel(shape, voxel_size_mm, b0_dir):
    """Unit dipole kernel D(k) = 1/3 - (k.b)^2/|k|^2 on an FFT grid (array of shape; D(0) = 0) for b = b0_dir, B0 in
    ARRAY-axis components.
    b0_dir may have any length (normalized here, sign irrelevant); for a tilted volume it is not (0, 0, 1): use
    b0_dir_from_affine(affine). voxel_size_mm: voxel size along each array axis (physical k in cycles/mm)."""
    b = np.asarray(b0_dir, float)
    b = b / np.linalg.norm(b)
    k = kspace_grid(shape, voxel_size_mm)
    k2 = sum(c**2 for c in k)
    kb = sum(c * bi for c, bi in zip(k, b))
    with np.errstate(divide="ignore", invalid="ignore"):
        D = 1.0 / 3.0 - kb**2 / k2
    D[k2 == 0] = 0.0
    return D


def ppm_per_hz(b0_T=None, gamma_bar=GAMMA_BAR_1H, imaging_frequency_mhz=None, b0_t=None):
    """ppm of field per Hz (float): 1e6 / (gamma_bar x b0_T) = 1 / imaging frequency in MHz.
    Give exactly one of b0_T (tesla; b0_t is an alias; gamma_bar in Hz/T) and imaging_frequency_mhz, the frequency
    the scanner stores (a nominal 3 T magnet can run a few percent below 3.0 T; the imaging frequency gives the
    true field). ValueError for a field outside 0 to 25 T (a frequency typed as tesla)."""
    return 1e6 / (gamma_bar * _b0_tesla(b0_T, b0_t, imaging_frequency_mhz, gamma_bar, "ppm_per_hz"))


def field_from_chi(
    chi_ppm,
    voxel_size_mm,
    b0_dir,
    b0_T=None,
    gamma_bar=GAMMA_BAR_1H,
    pad=1.5,
    imaging_frequency_mhz=None,
    b0_t=None,
):
    """Forward model: field in Hz [i, j, k] of a susceptibility distribution chi_ppm [i, j, k] (zero padded by pad).
    voxel_size_mm and b0_dir (ARRAY-axis components) as in dipole_kernel; b0_T in tesla (alias b0_t) or
    imaging_frequency_mhz, with gamma_bar in Hz/T, as in ppm_per_hz."""
    sh = chi_ppm.shape
    ps = padded_shape(sh, pad)
    D = dipole_kernel(ps, voxel_size_mm, b0_dir)
    f = _convolve(_pad(np.asarray(chi_ppm, float), ps), D)
    return _crop(f, sh) / ppm_per_hz(b0_T, gamma_bar, imaging_frequency_mhz, b0_t)


def sphere_kernel(shape, voxel_size_mm, radius_mm):
    """Normalized spherical mean-value kernel (array of shape, sum 1) of physical radius_mm for voxel_size_mm,
    centred at index 0 (FFT layout)."""
    # signed distances in mm
    ax = [np.fft.fftfreq(n, d=1.0 / n) * v for n, v in zip(shape, voxel_size_mm)]
    g = np.meshgrid(*ax, indexing="ij")
    s = (sum(c**2 for c in g) <= radius_mm**2).astype(float)
    return s / s.sum()


def erode(mask, voxel_size_mm, radius_mm):
    """Mask eroded by a physical radius_mm (bool array: voxels whose whole sphere lies inside mask), voxel_size_mm
    along the array axes."""
    m = np.asarray(mask, bool)
    ps = padded_shape(m.shape, 1.2)
    S = sphere_kernel(ps, voxel_size_mm, radius_mm)
    c = _convolve(_pad(m.astype(float), ps), np.fft.fftn(S))
    return _crop(c, m.shape) > 1 - 1e-6


def laplacian_unwrap(phase, voxel_size_mm, pad=1.25):
    """Laplacian unwrapping (Schofield & Zhu 2003) of phase [i, j, k] in rad: the unwrapped phase up to a harmonic
    function (array; zero padded by pad, voxel_size_mm along the array axes).
    Background-field removal discards the harmonic part in theory; in practice it spreads errors from noise and
    steep fields into the brain (test 4 of test_qsm_lib.py), so mask_unwrap is the default."""
    sh = phase.shape
    ps = padded_shape(sh, pad)
    k = kspace_grid(ps, voxel_size_mm)
    k2 = (2 * np.pi) ** 2 * sum(c**2 for c in k)
    s, c = _pad(np.sin(phase), ps), _pad(np.cos(phase), ps)
    L = c * _convolve(s, -k2) - s * _convolve(c, -k2)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = np.where(k2 > 0, -1.0 / k2, 0.0)
    return _crop(_convolve(L, inv), sh)


def mask_unwrap(phase, mask, n_iter=3000, tol=1e-6):
    """Unwrap phase (rad, any dimension) using the voxels of mask only: the phase + 2 pi n, zero outside mask.
    Least squares on the wrapped neighbour differences (conjugate gradients, at most n_iter steps to relative
    residual tol), then made congruent with the data. Exact where true neighbour steps stay below pi; one offset
    per mask."""
    m = np.asarray(mask, bool)
    ph = np.asarray(phase, float)
    nd = ph.ndim
    pairs = []
    for ax in range(nd):
        s0 = tuple(slice(0, -1) if a == ax else slice(None) for a in range(nd))
        s1 = tuple(slice(1, None) if a == ax else slice(None) for a in range(nd))
        both = m[s0] & m[s1]
        pairs.append((s0, s1, both, np.where(both, np.angle(np.exp(1j * (ph[s1] - ph[s0]))), 0.0)))

    def DtD(u, use_data=False):
        out = np.zeros(ph.shape)
        for s0, s1, both, d in pairs:
            g = d if use_data else np.where(both, u[s1] - u[s0], 0.0)
            out[s1] += g
            out[s0] -= g
        return out

    b = DtD(None, use_data=True)
    x = np.where(m, ph, 0.0)
    r = (b - DtD(x)) * m
    p = r.copy()
    rs = np.sum(r * r)
    b2 = max(np.sum(b * b), 1e-30)
    for _ in range(n_iter):
        if rs < tol**2 * b2:
            break
        Ap = DtD(p) * m
        a = rs / max(np.sum(p * Ap), 1e-30)
        x += a * p
        r -= a * Ap
        rn = np.sum(r * r)
        p = r + (rn / rs) * p
        rs = rn
    x = x + np.angle(np.mean(np.exp(1j * (ph - x))[m]))
    return (ph + 2 * np.pi * np.round((x - ph) / (2 * np.pi))) * m


def multiecho_field_hz(magnitude, phase_rad, te, voxel_size_mm, mask=None, method="spatial"):
    """Field in Hz [i, j, k] from multi-echo GRE magnitude and phase_rad [i, j, k, echo] (echo axis LAST), te in
    seconds, with phase(TE) = phase0(r) + 2 pi f TE.
    phase0 is removed by complex division by the first echo; f is the magnitude-weighted least-squares slope
    through the origin. method='spatial' (default): first echo difference by mask_unwrap, later ones temporally;
    'temporal': exact only when |f| < 1/(2 dTE_min); 'laplacian': legacy, needs voxel_size_mm. Zero outside mask
    (bool [i, j, k]). ValueError when te exceeds 1 s (milliseconds) or the last axis is not len(te)."""
    te = _echo_times(te, (magnitude, phase_rad), "multiecho_field_hz")
    o = np.argsort(te)
    te = te[o]
    if method not in ("spatial", "temporal", "laplacian"):
        raise ValueError(
            f"multiecho_field_hz: method must be 'spatial', 'temporal' or 'laplacian', got {method!r}"
        )
    mag = np.asarray(magnitude, float)[..., o]
    ph = np.asarray(phase_rad, float)[..., o]
    m = np.ones(mag.shape[:-1], bool) if mask is None else np.asarray(mask, bool)
    z0 = mag[..., 0] * np.exp(1j * ph[..., 0])
    num = np.zeros(mag.shape[:-1])
    den = np.zeros(mag.shape[:-1])
    f_prev = None
    for e in range(1, len(te)):
        d = np.angle(mag[..., e] * np.exp(1j * ph[..., e]) * np.conj(z0))
        dt = te[e] - te[0]
        if method == "spatial" and f_prev is None:
            du = mask_unwrap(d, m)
        elif method in ("temporal", "spatial"):
            du = (
                d
                if f_prev is None
                else d + 2 * np.pi * np.round((2 * np.pi * f_prev * dt - d) / (2 * np.pi))
            )
        else:
            du = laplacian_unwrap(d, voxel_size_mm)
        w = (mag[..., e] * mag[..., 0]) ** 2
        num += w * dt * du
        den += w * dt**2
        f_prev = num / np.maximum(den, 1e-30) / (2 * np.pi)
    return f_prev if mask is None else f_prev * m


def phase_misfit_fraction(magnitude, phase_rad, te, field_hz, mask, tol_rad=1.0):
    """Self-check of a field map, want < 0.01 (float): the fraction of mask voxels where 2 pi f dTE misses a measured
    echo phase by more than tol_rad, or f jumps by more than 1/(2 dTE_min) to a neighbour (te in seconds).
    It finds unwrap errors, aliasing and harmonic offsets. It is blind to a common scale error (te in ms scales
    the field by 1/1000 and still fits), which is why te above 1 s raises. magnitude, phase_rad [i, j, k, echo],
    te in seconds, field_hz and mask [i, j, k]."""
    te = _echo_times(te, (magnitude, phase_rad), "phase_misfit_fraction")
    o = np.argsort(te)
    te = te[o]
    mag = np.asarray(magnitude, float)[..., o]
    ph = np.asarray(phase_rad, float)[..., o]
    m = np.asarray(mask, bool)
    bad = np.zeros(m.shape, bool)
    z0 = mag[..., 0] * np.exp(1j * ph[..., 0])
    for e in range(1, len(te)):
        z = (
            mag[..., e]
            * np.exp(1j * ph[..., e])
            * np.conj(z0)
            * np.exp(-2j * np.pi * field_hz * (te[e] - te[0]))
        )
        bad |= np.abs(np.angle(z)) > tol_rad
    lim = 0.5 / np.min(np.diff(te))
    f = np.asarray(field_hz, float)
    for ax in range(m.ndim):
        s0 = tuple(slice(0, -1) if a == ax else slice(None) for a in range(m.ndim))
        s1 = tuple(slice(1, None) if a == ax else slice(None) for a in range(m.ndim))
        j = m[s0] & m[s1] & (np.abs(f[s1] - f[s0]) > lim)
        bad[s0] |= j
        bad[s1] |= j
    return float(bad[m].mean())


def vsharp(field_hz, mask, voxel_size_mm, radii_mm=None, threshold=0.05):
    """V-SHARP background field removal (Li et al. 2011; Wu et al. 2012) of field_hz [i, j, k] inside mask: returns
    (local_field_hz, valid_mask), valid_mask = mask eroded by the smallest radius.
    Spherical mean-value filtering with radii_mm decreasing towards the mask boundary, then deconvolution with
    the largest-radius kernel (truncated below threshold). Default radii: from 12 mm down to 2 voxels of the
    coarsest axis. voxel_size_mm along the array axes in mm (a warning outside 0.02 to 20 mm)."""
    _check_voxel_mm(voxel_size_mm, "vsharp")
    m = np.asarray(mask, bool)
    sh = m.shape
    vmax = float(max(voxel_size_mm))
    if radii_mm is None:
        radii_mm = np.arange(12.0, 2 * vmax - 1e-6, -vmax)
    radii_mm = sorted(np.atleast_1d(radii_mm), reverse=True)
    ps = padded_shape(sh, 1.25)
    F = np.fft.fftn(_pad(np.asarray(field_hz, float) * m, ps))
    delta = np.zeros(ps)
    delta[(0,) * len(ps)] = 1.0
    out = np.zeros(sh)
    assigned = np.zeros(sh, bool)
    S_big = None
    for r in radii_mm:
        S = np.fft.fftn(delta - sphere_kernel(ps, voxel_size_mm, r)).real
        if S_big is None:
            S_big = S
        er = erode(m, voxel_size_mm, r)
        fr = _crop(np.real(np.fft.ifftn(S * F)), sh)
        new = er & ~assigned
        out[new] = fr[new]
        assigned |= er
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = np.where(np.abs(S_big) > threshold, 1.0 / S_big, 0.0)
    local = _crop(_convolve(_pad(out * assigned, ps), inv), sh)
    valid = erode(m, voxel_size_mm, radii_mm[-1])
    return local * valid, valid


def _cg(A, b, n_iter, tol, residual=None):
    """Conjugate gradients for A x = b from x = 0: at most n_iter steps, to relative residual tol.
    residual: the start residual b - A(0) if the caller evaluates it (changed in place); None stands for b."""
    x = np.zeros(b.shape)
    r = b.copy() if residual is None else residual
    p = r.copy()
    rs = np.sum(r * r)
    b2 = np.sum(b * b)
    for _ in range(n_iter):
        Ap = A(p)
        a = rs / max(np.sum(p * Ap), 1e-30)
        x += a * p
        r -= a * Ap
        rn = np.sum(r * r)
        if rn < tol**2 * b2:
            break
        p = r + (rn / rs) * p
        rs = rn
    return x


def pdf_background(
    field_hz, mask, voxel_size_mm, b0_dir, weights=None, n_iter=200, tol=1e-6, pad=1.5
):
    """Background field removal by projection onto dipole fields (Liu et al., NMR Biomed 2011) of field_hz
    [i, j, k]: returns (local_hz, mask).
    The field inside mask is fitted with dipoles placed only OUTSIDE it (least squares, conjugate gradients, at
    most n_iter steps to relative residual tol, grid zero padded by pad); that fitted part is the background.
    Handles strong air/sinus fields and keeps the local field up to the mask edge. weights: optional data weights
    (e.g. magnitude) inside the mask. voxel_size_mm in mm (a warning outside 0.02 to 20 mm) and b0_dir in
    ARRAY-axis components, as in dipole_kernel."""
    _check_voxel_mm(voxel_size_mm, "pdf_background")
    m = np.asarray(mask, bool)
    sh = m.shape
    ps = padded_shape(sh, pad)
    M = _pad(m.astype(float), ps)
    out = 1.0 - M
    w2 = M if weights is None else _pad(np.asarray(weights, float) ** 2, ps) * M
    D = dipole_kernel(ps, voxel_size_mm, b0_dir)
    f = _pad(np.asarray(field_hz, float), ps)

    def normal_operator(x):
        return out * _convolve(w2 * _convolve(out * x, D), D)

    x = _cg(normal_operator, out * _convolve(w2 * f, D), n_iter, tol)
    bg = _crop(_convolve(out * x, D), sh)
    return (np.asarray(field_hz, float) - bg) * m, m


def invert_tkd(
    local_hz,
    mask,
    voxel_size_mm,
    b0_dir,
    b0_T=None,
    threshold=0.19,
    gamma_bar=GAMMA_BAR_1H,
    imaging_frequency_mhz=None,
    b0_t=None,
):
    """Truncated k-space division (Shmueli et al. 2009) of the local field local_hz [i, j, k] in Hz: chi in ppm
    inside mask (array), not yet referenced.
    Fast, but streaks and underestimates (about the fraction of k-space truncated at threshold). Prefer
    invert_cg_l2 for values; use TKD as an independent check. voxel_size_mm and b0_dir (ARRAY-axis components) as
    in dipole_kernel; b0_T in tesla (alias b0_t) or imaging_frequency_mhz, with gamma_bar in Hz/T, as in ppm_per_hz."""
    sh = local_hz.shape
    ps = padded_shape(sh, 1.5)
    D = dipole_kernel(ps, voxel_size_mm, b0_dir)
    Dt = np.where(np.abs(D) >= threshold, D, threshold * np.where(D >= 0, 1.0, -1.0))
    Dinv = np.where(D == 0, 0.0, 1.0 / Dt)
    scale = ppm_per_hz(b0_T, gamma_bar, imaging_frequency_mhz, b0_t)
    chi = _convolve(_pad(np.asarray(local_hz, float) * scale * mask, ps), Dinv)
    return _crop(chi, sh) * mask


def invert_cg_l2(
    local_hz,
    mask,
    voxel_size_mm,
    b0_dir,
    b0_T=None,
    lam=5e-4,
    weights=None,
    n_iter=200,
    tol=1e-4,
    gamma_bar=GAMMA_BAR_1H,
    imaging_frequency_mhz=None,
    b0_t=None,
):
    """Dipole inversion of the local field local_hz [i, j, k] in Hz by conjugate gradients: chi in ppm inside mask
    (array), not yet referenced.
    Solves min || W M (D chi - f) ||^2 + lam || grad chi ||^2 with the data term only inside mask (f in ppm),
    the gradient in 1/mm from voxel_size_mm (a warning outside 0.02 to 20 mm), optional data weights W, at most
    n_iter steps to relative residual tol. b0_dir in ARRAY-axis components as in dipole_kernel; b0_T in tesla
    (alias b0_t) or imaging_frequency_mhz, with gamma_bar in Hz/T, as in ppm_per_hz.
    The susceptibility step of an object comes back low, and lam does not recover it. Measured on the analytic
    field of a sphere (1.5 x 1.5 x 2 mm voxels, 3 T, mask radius 30 mm): 0.94, 0.90, 0.73, 0.69 of the true step for
    radii 4, 6, 9, 14 mm (lam 5e-5 to 5e-3 moves it by at most 0.03, 600 iterations by 0.01; mask radius 20 or 45 mm
    at radius 9 mm: 0.65 or 0.80), and 0.94, 0.89, 0.70, 0.49 after run_pipeline with a background source. The
    factor for your geometry is the "chi scale" printed by python qsm_lib.py --selftest with your acquisition:
    state it with reported values."""
    _check_voxel_mm(voxel_size_mm, "invert_cg_l2")
    scale = ppm_per_hz(b0_T, gamma_bar, imaging_frequency_mhz, b0_t)
    sh = local_hz.shape
    ps = padded_shape(sh, 1.5)
    m = _pad(np.asarray(mask, float), ps)
    w2 = m if weights is None else _pad(np.asarray(weights, float) ** 2, ps) * m
    D = dipole_kernel(ps, voxel_size_mm, b0_dir)
    k = kspace_grid(ps, voxel_size_mm)
    v = voxel_size_mm
    # |finite difference|^2
    E2 = sum((2 - 2 * np.cos(2 * np.pi * c * vi)) / vi**2 for c, vi in zip(k, v))
    fppm = _pad(np.asarray(local_hz, float) * scale, ps)

    def normal_operator(x):
        return _convolve(w2 * _convolve(x, D), D) + lam * _convolve(x, E2)

    b = _convolve(w2 * fppm, D)
    # the start residual is evaluated, not taken to be b: an infinite lam makes it NaN, and a lam of the wrong type
    # or shape raises here even with n_iter=0
    x = _cg(normal_operator, b, n_iter, tol, residual=b - normal_operator(np.zeros(ps)))
    return _crop(x, sh) * np.asarray(mask, bool)


def _reference_voxels(rois, reference_label, mask, who):
    """Bool map of the reference region (rois == reference_label, inside mask if given); ValueError when it is empty."""
    r = np.asarray(rois)
    sel = r == reference_label
    if mask is not None:
        sel &= np.asarray(mask, bool)
    if not sel.any():
        there = np.unique(
            r[(r > 0) & (np.ones(r.shape, bool) if mask is None else np.asarray(mask, bool))]
        ).tolist()[:20]
        raise ValueError(
            f"{who}: reference_label {reference_label!r} has no voxel in rois{'' if mask is None else ' inside mask'} "
            f"(labels there: {there}); a missing reference region is not a reference of 0"
        )
    return sel


def reference_to_roi(chi, rois, reference_label, mask=None):
    """Subtract the mean chi of a reference region (e.g. ventricular CSF): returns (chi_ref, reference_mean).
    chi [i, j, k] in ppm; the region is rois == reference_label (integer label map), inside mask if given; chi_ref
    is zero outside mask. ValueError when the label has no voxel there (a missing reference is not a reference
    of 0)."""
    sel = _reference_voxels(rois, reference_label, mask, "reference_to_roi")
    ref = float(np.mean(chi[sel]))
    return (chi - ref) * (np.ones_like(chi) if mask is None else np.asarray(mask, bool)), ref


def roi_means(values, rois, mask=None):
    """Mean of values per nonzero label of rois, restricted to mask if given: {label: (mean, n_voxels)}."""
    out = {}
    r = np.asarray(rois)
    for lab in np.unique(r[r > 0]):
        sel = (r == lab) if mask is None else ((r == lab) & np.asarray(mask, bool))
        if sel.any():
            out[int(lab)] = (float(np.mean(values[sel])), int(sel.sum()))
    return out


def synthetic_head(
    shape=(64, 64, 40),
    voxel_size_mm=(1.5, 1.5, 2.0),
    b0_dir=(0.0, 0.26, 0.966),
    b0_T=3.0,
    te=(0.004, 0.009, 0.014, 0.019),
    noise=0.02,
    seed=0,
    b0_t=None,
):
    """Simulated multi-echo head for self-tests (te in seconds, b0_T in tesla, b0_dir in ARRAY-axis components): a
    dict with mag, phase [i, j, k, echo] (wrapped, rad), te, mask, rois (1..4 nuclei, 5 CSF), chi_ppm (truth,
    CSF-referenced inside the brain), local_hz (truth), voxel_size_mm, b0_dir, b0_T.
    A brain ellipsoid (74 x 74 x 58 mm) with deep nuclei and ventricles inside a head (92 x 92 x 76 mm), strong air
    and sinus sources outside the brain, smooth nonzero phase0, at the centre of a grid of shape with
    voxel_size_mm (a grid smaller than the head cuts it). b0_t is an alias of b0_T; noise = phase noise SD in rad
    where the magnitude is 1; seed of the noise."""
    b0_T = b0_T if b0_t is None else b0_t
    rng = np.random.default_rng(seed)
    v = np.asarray(voxel_size_mm, float)
    g = np.meshgrid(*[(np.arange(n) - n / 2) * vi for n, vi in zip(shape, v)], indexing="ij")
    x, y, z = g

    def ell(c, r):
        return ((x - c[0]) / r[0]) ** 2 + ((y - c[1]) / r[1]) ** 2 + ((z - c[2]) / r[2]) ** 2 <= 1

    head = ell((0, 0, 0), (46, 46, 38))
    brain = ell((0, 0, 0), (37, 37, 29))  # scalp/skull margin outside the mask
    chi = np.zeros(shape)
    rois = np.zeros(shape, np.uint8)
    nuclei = [
        ((-12, 6, 2), (6, 5, 6), 0.12),
        ((12, 6, 2), (6, 5, 6), 0.08),
        ((-8, -10, -4), (4, 4, 5), 0.18),
        ((10, -9, -4), (5, 4, 5), 0.05),
    ]
    for i, (c, r, val) in enumerate(nuclei, 1):
        sel = ell(c, r)
        chi[sel] = val
        rois[sel] = i
    csf = ell((0, 12, 6), (4, 7, 6))
    chi[csf] = -0.02
    rois[csf] = 5
    tex = brain & ~(rois > 0)
    chi[tex] += (0.01 * np.sin(x / 9.0) * np.cos(y / 11.0))[tex]  # mild texture
    air = ((~head) | ell((0, 42, -14), (10, 3, 6))) & ~brain  # outside air and a frontal sinus
    chi_all = chi * brain + 9.4 * air
    f_total = field_from_chi(chi_all, v, b0_dir, b0_T)
    f_local = field_from_chi(chi * brain, v, b0_dir, b0_T)
    phase0 = 0.8 * np.sin(x / 30.0) + 0.5 * np.cos(y / 25.0) + 0.3
    mag = np.where(head & ~air, 1.0, 0.03)
    te = np.asarray(te, float)
    ph = np.stack([np.angle(np.exp(1j * (phase0 + 2 * np.pi * f_total * t))) for t in te], -1)
    ph = np.angle(
        np.exp(1j * (ph + noise * rng.normal(size=ph.shape) / np.maximum(mag[..., None], 1e-3)))
    )
    chi_ref = (chi - np.mean(chi[csf])) * brain
    return dict(
        mag=np.repeat(mag[..., None], len(te), -1),
        phase=ph,
        te=te,
        mask=brain,
        rois=rois * brain,
        chi_ppm=chi_ref,
        local_hz=f_local * brain,
        voxel_size_mm=tuple(v),
        b0_dir=b0_dir,
        b0_T=b0_T,
    )


def _corr(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float(np.sum(a * b) / np.sqrt(np.sum(a * a) * np.sum(b * b)))


def run_pipeline(
    magnitude,
    phase_rad,
    te,
    mask,
    voxel_size_mm,
    b0_dir=None,
    b0_T=None,
    rois=None,
    reference_label=None,
    lam=5e-4,
    gamma_bar=GAMMA_BAR_1H,
    affine=None,
    imaging_frequency_mhz=None,
    b0_t=None,
):
    """Default QSM chain on multi-echo GRE magnitude and phase_rad [i, j, k, echo] (echo axis LAST, te in seconds,
    b0_dir in ARRAY-axis components or affine, b0_T in tesla): field -> PDF -> CG-L2 -> optional reference; a dict
    with chi_ppm, field_hz, local_hz, reference_mean, phase_misfit_fraction, field_ok (False: discard chi_ppm).
    Returned: chi_ppm, field_hz, local_hz are [i, j, k]; reference_mean (ppm) was subtracted; field_ok means
    phase_misfit_fraction < 0.01, otherwise a warning: the field map is wrong and chi_ppm with it; b0_dir as used.
    Arguments: mask bool [i, j, k]; voxel_size_mm along the array axes; b0_dir = B0 in ARRAY-axis components, or
    b0_dir=None with affine (then b0_dir_from_affine(affine); a tilted volume is not (0, 0, 1)); b0_T in tesla
    (alias b0_t) or imaging_frequency_mhz, with gamma_bar in Hz/T; rois with reference_label: chi is referenced to
    the mean of that label inside mask (ValueError when it has no voxel there); lam as in invert_cg_l2.
    Phase convention: phase(TE) = phase0 + 2 pi f TE (negate phase_rad for the opposite sign: the misfit cannot
    tell, chi flips). The chi step of an object comes back low (0.5 to 0.9 of the truth for a sphere, numbers
    in invert_cg_l2): state the "chi scale" of python qsm_lib.py --selftest with reported values."""
    b0 = _b0_tesla(b0_T, b0_t, imaging_frequency_mhz, gamma_bar, "run_pipeline")
    if (b0_dir is None) == (affine is None):
        raise ValueError(
            "run_pipeline: give b0_dir (B0 in ARRAY-axis components) or affine (b0_dir=None, then "
            "b0_dir_from_affine(affine) is used), not both and not neither"
        )
    if b0_dir is None:
        b0_dir = b0_dir_from_affine(affine)
    if reference_label is not None:
        if rois is None:
            raise ValueError(
                "run_pipeline: reference_label needs rois (the integer label map that holds it)"
            )
        _reference_voxels(rois, reference_label, mask, "run_pipeline")  # fail before the long part
    f = multiecho_field_hz(magnitude, phase_rad, te, voxel_size_mm, mask)
    w = np.sqrt(np.mean(np.asarray(magnitude, float) ** 2, -1)) * mask
    loc, _ = pdf_background(f, mask, voxel_size_mm, b0_dir, weights=w / max(w.max(), 1e-30))
    chi = invert_cg_l2(loc, mask, voxel_size_mm, b0_dir, b0, lam=lam, gamma_bar=gamma_bar)
    ref = 0.0
    if rois is not None and reference_label is not None:
        chi, ref = reference_to_roi(chi, rois, reference_label, mask)
    misfit = phase_misfit_fraction(magnitude, phase_rad, te, f, mask)
    if not misfit < 0.01:
        warnings.warn(
            f"run_pipeline: phase_misfit_fraction {misfit:.3f} is not below 0.01: the field map does not "
            f"reproduce the echo phases (unwrap error, phase not in radians, wrong te), so chi_ppm is not "
            f"valid (field_ok = False)",
            stacklevel=2,
        )
    return dict(
        field_hz=f,
        local_hz=loc,
        chi_ppm=chi,
        reference_mean=ref,
        phase_misfit_fraction=misfit,
        field_ok=bool(misfit < 0.01),
        b0_dir=tuple(float(c) for c in np.asarray(b0_dir, float) / np.linalg.norm(b0_dir)),
    )


def _selftest(argv):
    """The --selftest command: run_pipeline on synthetic_head with the given acquisition. Prints one PASS or FAIL
    line per comparison (deep local field, phase misfit), the chi scale relative to truth without a verdict, and
    the verdict of the two comparisons in the last line; returns the exit status (1 on FAIL)."""
    known = {
        "selftest": 0,
        "shape": 3,
        "voxel": 3,
        "b0-dir": 3,
        "b0": 1,
        "te": None,
        "max-voxels": 1,
    }
    opts, key = {}, None
    try:
        for a in argv:
            if a.startswith("--"):
                key = a[2:]
                opts[key] = []
            else:
                opts[key].append(float(a))
        bad = [
            k
            for k, v in opts.items()
            if k not in known
            or (known[k] is not None and len(v) != known[k])
            or (k == "te" and len(v) < 2)
        ]
    except (KeyError, ValueError):
        bad = ["?"]
    if bad:
        print(
            f"FAIL qsm_lib self-test: cannot read the option(s) {', '.join('--' + b for b in bad)}; use --selftest [--shape NI NJ NK] "
            f"[--voxel VI VJ VK (mm)] [--b0-dir BI BJ BK] [--b0 TESLA] [--te TE1 TE2 ... (seconds)] [--max-voxels N]"
        )
        return 1
    kw = {
        n: tuple(opts[k])
        for k, n in (("voxel", "voxel_size_mm"), ("b0-dir", "b0_dir"), ("te", "te"))
        if k in opts
    }
    if "b0" in opts:
        kw["b0_T"] = opts["b0"][0]
    vox = kw.get("voxel_size_mm", (1.5, 1.5, 2.0))
    shape = tuple(int(v) for v in opts.get("shape", (64, 64, 40)))
    cap = int(opts.get("max-voxels", [200000])[0])
    asked = shape  # the default grid has 163840 voxels
    if int(np.prod(shape)) > cap:
        # keep the voxel size (it sets the phase step per voxel and the kernel); first drop the field of view beyond
        # the default 96 x 96 x 80 mm, which holds the whole synthetic head, then shrink all axes by one factor
        shape = tuple(
            int(min(n, 2 * np.ceil(0.5 * fov / v)))
            for n, fov, v in zip(shape, (96.0, 96.0, 80.0), vox)
        )
        if int(np.prod(shape)) > cap:
            s = (cap / np.prod(shape)) ** (1 / 3)
            shape = tuple(max(8, int(2 * np.floor(0.5 * n * s))) for n in shape)
    kw["shape"] = shape
    fov = [n * v for n, v in zip(shape, vox)]
    cut = any(f < need for f, need in zip(fov, (92.0, 92.0, 76.0)))
    if shape != asked:
        print(
            f"{'WARN' if cut else 'NOTE'} grid {' x '.join(str(n) for n in asked)} has more than --max-voxels {cap} voxels: the self-test runs on "
            f"the central {' x '.join(str(n) for n in shape)} voxels of the same voxel size"
            + (
                ", which cut the synthetic head (92 x 92 x 76 mm): "
                "air and sinus fields are weaker than on the full grid and a PASS says less; raise --max-voxels to run more"
                if cut
                else ", which hold the whole synthetic head"
            )
        )
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # the lines below carry the verdict
            h = synthetic_head(**kw)
            out = run_pipeline(
                h["mag"],
                h["phase"],
                h["te"],
                h["mask"],
                h["voxel_size_mm"],
                h["b0_dir"],
                h["b0_T"],
                h["rois"],
                5,
            )
        deep = erode(h["mask"], h["voxel_size_mm"], 10)
        rm = roi_means(out["chi_ppm"], h["rois"], h["mask"])
        tm = roi_means(h["chi_ppm"], h["rois"], h["mask"])
        est = np.array([rm[k][0] for k in sorted(rm) if k != 5])
        tru = np.array([tm[k][0] for k in sorted(tm) if k != 5])
        c = _corr(out["local_hz"][deep], h["local_hz"][deep])
        slope = float(np.sum(est * tru) / np.sum(tru * tru))
    except Exception as e:  # a self-test that cannot run has not passed
        print(f"FAIL qsm_lib self-test did not run: {type(e).__name__}: {e}")
        return 1
    checks = [
        (c >= 0.9, f"deep local field corr {c:.3f} (want >= 0.9)"),
        (
            out["phase_misfit_fraction"] < 0.01,
            f"phase misfit {out['phase_misfit_fraction']:.3f} (want < 0.01)",
        ),
    ]
    for ok, text in checks:
        print(("PASS " if ok else "FAIL ") + text)
    print(
        f"NOTE chi scale relative to truth {slope:.2f} (slope of the ROI means, no verdict: chi differences come back multiplied "
        f"by it; state it with reported chi); ROI corr {_corr(est, tru):.3f}"
    )
    n_ok = sum(bool(ok) for ok, _ in checks)
    print(
        f"{'PASS' if n_ok == len(checks) else 'FAIL'} qsm_lib self-test: {n_ok} of {len(checks)} comparisons pass on a synthetic head, grid "
        f"{' x '.join(str(n) for n in shape)}, voxel {' x '.join(f'{v:g}' for v in vox)} mm, B0 {h['b0_T']:g} T, TE "
        f"{', '.join(f'{t:g}' for t in h['te'])} s"
    )
    return 0 if n_ok == len(checks) else 1


if __name__ == "__main__":
    import sys

    if "--selftest" in sys.argv:
        sys.exit(_selftest(sys.argv[1:]))
