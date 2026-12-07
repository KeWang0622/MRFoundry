"""MRFoundry hardware and safety helpers (numpy, scipy). Conventions: SI units (m, s, A, T, Hz, W/kg; a result
has the unit of its input, so uT in gives uT out); z is the magnet bore axis; a coil or channel axis is FIRST and
the echo axis LAST; a field map f (Hz) means image phase(TE) = phi0 + 2 pi f TE; a noise covariance is
Psi = E[n n^H], so Psi_ii is twice the variance of one real component; the text of a warning starts with WARN.

Every function is checked against an analytic case in test_hwlib.py. `python mrfoundry_hwlib.py --api NAME`
prints the contract of one helper. These helpers support research calculations; they do not replace vendor
safety supervision, validated EM simulation or a site MR safety programme.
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

MU0 = 1.25663706212e-6  # vacuum permeability, T*m/A (CODATA 2018)
GAMMA_BAR_1H = 42.577478518e6  # 1H gyromagnetic ratio / 2pi, Hz/T (Pulseq files and check_exported_seq.py use 42.576e6)
K_BOLTZMANN = 1.380649e-23  # Boltzmann constant, J/K (exact in the SI of 2019)


def _warn(text, depth=1):
    """warnings.warn located at the caller of the public helper (depth: helper frames in between)."""
    warnings.warn(text, stacklevel=2 + depth)


def _jsonable(v):
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return v.tolist()
    return v.item() if isinstance(v, np.generic) else v


def _max_window_sum(p, n, repeat=False):
    """Largest sum of n consecutive samples of p; repeat=True takes p as one period of a periodic series."""
    if repeat:
        q, r = divmod(n, len(p))
        if r == 0:
            return q * np.sum(p)
        cs = np.concatenate([[0.0], np.cumsum(np.concatenate([p, p[:r]]))])
        return q * np.sum(p) + np.max(cs[r:] - cs[:-r])
    cs = np.concatenate([[0.0], np.cumsum(p)])
    return np.max(cs[n:] - cs[:-n])


# --------------------------------------------------------------------------- fields
def biot_savart(points, path, current=1.0, closed=True, chunk=4096):
    """Magnetic flux density (T) at points (..., 3) from a filamentary polyline; returns (..., 3) = (Bx, By, Bz).

    points, path: metres; path (M, 3) vertices, closed=True joins the last vertex to the first; current: one
    value in A (N turns: N * I); chunk: points per batch (memory only). Uses the exact field of each straight
    segment, so a curved wire is approximated only by its polyline: refine the discretization until the result
    converges (for a circle the relative error falls roughly as 1/n_segments^2). A point on the wire returns a
    finite, meaningless value.
    """
    pts = np.asarray(points, float)
    shp = pts.shape
    pts = pts.reshape(-1, 3)
    path = np.asarray(path, float)
    if closed:
        path = np.vstack([path, path[:1]])
    a, b = path[:-1], path[1:]
    out = np.zeros_like(pts)
    for s in range(0, len(pts), chunk):
        p = pts[s : s + chunk, None, :]
        r1, r2 = a[None] - p, b[None] - p
        n1, n2 = np.linalg.norm(r1, axis=-1), np.linalg.norm(r2, axis=-1)
        cross = np.cross(r1, r2)
        den = n1 * n2 * (n1 * n2 + np.sum(r1 * r2, axis=-1))
        with np.errstate(divide="ignore", invalid="ignore"):
            f = np.where(den > 1e-30, (n1 + n2) / den, 0.0)
        out[s : s + chunk] = np.sum(cross * f[..., None], axis=1)
    return (MU0 * current / (4 * np.pi) * out).reshape(shp)


def circle_path(radius, n=720, center=(0.0, 0.0, 0.0), z=0.0, normal=(0.0, 0.0, 1.0)):
    """Closed circular loop of n vertices (n, 3) in metres, counter-clockwise seen from the tip of normal.

    Positive current then gives a field along +normal on the loop axis (default normal +z: +Bz). radius (m);
    center (3,) in m; z: shift of the loop plane along normal (m), added to center; normal: the loop axis (any
    length)."""
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    c = np.asarray(center, float)
    k = np.asarray(normal, float)
    if tuple(k) == (0.0, 0.0, 1.0):
        return np.stack(
            [c[0] + radius * np.cos(t), c[1] + radius * np.sin(t), np.full(n, c[2] + z)], -1
        )
    k = k / np.linalg.norm(k)
    u = np.cross(np.eye(3)[np.argmin(np.abs(k))], k)
    u /= np.linalg.norm(u)
    v = np.cross(k, u)
    return c + z * k + radius * (np.cos(t)[:, None] * u + np.sin(t)[:, None] * v)


def loop_bz_on_axis(radius, z, current=1.0):
    """Analytic on-axis Bz (T) of a circular loop (radius m, current A) centred at z=0, at height z (m)."""
    z = np.asarray(z, float)
    return MU0 * current * radius**2 / (2 * (radius**2 + z**2) ** 1.5)


def finite_solenoid_bz_center(turns_per_m, current, length, radius):
    """Analytic Bz (T) at the centre of a finite thin solenoid: turns_per_m (1/m), current (A), length and radius (m)."""
    return MU0 * turns_per_m * current * (length / 2) / np.sqrt((length / 2) ** 2 + radius**2)


def gradient_metrics(coords, bz, axis=0, roi=None, current=1.0):
    """Linear gradient fit and linearity of a Bz field (T) sampled at coords (..., 3) in metres; returns a dict.

    axis: 0, 1 or 2, the coordinate the gradient runs along; roi: optional boolean selection of the samples;
    current (A) that produced bz. Fits bz = b0 + G * coord[axis] over the ROI (least squares). Returns the
    gradient G (T/m), efficiency G/current (T/m/A and mT/m/A), the offset b0 (T), and the
    deviation from the fitted linear field: maximum and RMS absolute deviation (T),
    the maximum deviation normalized by |G| * r_max (r_max = largest |coord| along the
    axis inside the ROI), and the maximum pointwise relative error |bz-b0-Gx|/|Gx|
    for points with |x| >= 0.1 r_max. State which definition you report: published
    'linearity' figures use different normalizations and ROI shapes (often the centre gradient, not the fit).
    """
    c = np.asarray(coords, float).reshape(-1, 3)
    f = np.asarray(bz, float).ravel()
    m = np.ones(len(f), bool) if roi is None else np.asarray(roi, bool).ravel()
    x = c[m, axis]
    A = np.stack([np.ones_like(x), x], 1)
    (b0, g), *_ = np.linalg.lstsq(A, f[m], rcond=None)
    dev = f[m] - (b0 + g * x)
    rmax = np.max(np.abs(x))
    far = np.abs(x) >= 0.1 * rmax
    rel = np.abs(dev[far]) / np.abs(g * x[far]) if np.any(far) and g != 0 else np.array([np.nan])
    return {
        "G_T_per_m": float(g),
        "efficiency_T_per_m_per_A": float(g / current),
        "efficiency_mT_per_m_per_A": float(1e3 * g / current),
        "offset_T": float(b0),
        "max_abs_dev_T": float(np.max(np.abs(dev))),
        "rms_dev_T": float(np.sqrt(np.mean(dev**2))),
        "max_dev_over_G_rmax": float(np.max(np.abs(dev)) / (abs(g) * rmax)) if g else float("nan"),
        "max_pointwise_rel_error": float(np.max(rel)),
        "r_max_m": float(rmax),
    }


# ----------------------------------------------------------------- spherical harmonics
HARMONIC_DEFINITIONS = {
    "Z0": "1",
    "X": "x",
    "Y": "y",
    "Z": "z",
    "Z2": "z^2 - (x^2 + y^2)/2",
    "ZX": "z x",
    "ZY": "z y",
    "X2-Y2": "x^2 - y^2",
    "XY": "x y",
    "Z3": "z^3 - 3 z (x^2 + y^2)/2",
    "Z2X": "x (4 z^2 - x^2 - y^2)",
    "Z2Y": "y (4 z^2 - x^2 - y^2)",
    "Z(X2-Y2)": "z (x^2 - y^2)",
    "ZXY": "x y z",
    "X3": "x^3 - 3 x y^2",
    "Y3": "3 x^2 y - y^3",
}


def solid_harmonics(x, y, z, order=2, r0=1.0):
    """Real solid harmonics up to order (0 to 3) as Cartesian polynomials of x, y, z (m), each divided by r0**l.

    Returns a dict name -> array of the shape of x; the polynomials are in HARMONIC_DEFINITIONS (unnormalized,
    z = magnet bore axis, l = degree of the polynomial); order > 3 raises ValueError. r0 (m) is a reference
    radius: a fitted coefficient then has the unit of the fitted map (Hz or T), and the term reaches that value
    where its polynomial / r0**l equals 1 (Z2 at (0, 0, r0), X2-Y2 at (r0, 0, 0)). It is not "the field at r0" of
    every term: on the sphere r = r0 the largest |term| is 1 for orders 0 and 1, Z2, X2-Y2, Z3, X3 and Y3, 0.5 for
    ZX, ZY and XY, and 0.19 to 1.38 for the other third-order terms. Vendor shim channels use their own
    normalizations, signs and sometimes 2xy instead of xy: calibrate each channel's measured field map per unit
    current instead of assuming these polynomials."""
    if order not in (0, 1, 2, 3):
        raise ValueError(
            f"order must be 0, 1, 2 or 3 (terms above third order are not defined here); got {order}"
        )
    x, y, z = (np.asarray(v, float) for v in (x, y, z))
    by_degree = [
        {"Z0": np.ones_like(x)},
        {"X": x, "Y": y, "Z": z},
        {
            "Z2": z**2 - (x**2 + y**2) / 2,
            "ZX": z * x,
            "ZY": z * y,
            "X2-Y2": x**2 - y**2,
            "XY": x * y,
        },
        {
            "Z3": z**3 - 1.5 * z * (x**2 + y**2),
            "Z2X": x * (4 * z**2 - x**2 - y**2),
            "Z2Y": y * (4 * z**2 - x**2 - y**2),
            "Z(X2-Y2)": z * (x**2 - y**2),
            "ZXY": x * y * z,
            "X3": x**3 - 3 * x * y**2,
            "Y3": 3 * x**2 * y - y**3,
        },
    ]
    return {
        k: v / r0**l for l, terms in enumerate(by_degree) if l <= order for k, v in terms.items()
    }


def fit_harmonics(field, x, y, z, mask=None, order=2, r0=1.0):
    """Least-squares solid-harmonic coefficients of a field map over a mask (unweighted); returns a dict.

    field: map in Hz or T; x, y, z: coordinates of every voxel in METRES, same shape as field (from
    voxel_world_coords; coordinates in mm or voxel indices rescale the coefficients silently); mask: optional
    boolean map, non-finite voxels are always left out; order, r0: as in solid_harmonics. Returns
    "coefficients" (name -> value in the unit of field), "residual_rms", "residual_std", "n_voxels"."""
    f = np.asarray(field, float)
    m = np.isfinite(f) if mask is None else (np.asarray(mask, bool) & np.isfinite(f))
    basis = solid_harmonics(x, y, z, order, r0)
    names = list(basis)
    A = np.stack([basis[k][m] for k in names], 1)
    coef, *_ = np.linalg.lstsq(A, f[m], rcond=None)
    resid = f[m] - A @ coef
    return {
        "coefficients": dict(zip(names, coef.tolist())),
        "residual_rms": float(np.sqrt(np.mean(resid**2))),
        "residual_std": float(np.std(resid)),
        "n_voxels": int(m.sum()),
    }


# --------------------------------------------------------------------------- shimming
def voxel_world_coords(affine, shape, mm_to_m=1e-3, frame="RAS", rotation=None):
    """World coordinates (x, y, z) of voxel centres in metres from a NIfTI affine (RAS+ mm); a tuple of 3 arrays.

    affine: 4 x 4, voxel index -> RAS+ millimetres; shape: the first three entries are used; mm_to_m: unit factor.
    frame: "RAS" (NIfTI: +x right, +y anterior, +z superior) or "LPS" (DICOM patient frame: x and y negated).
    rotation: optional 3 x 3 matrix applied after that, for a basis defined in another frame. Vendor shim terms
    are defined in the device (magnet) frame, which differs from the patient frame by sign changes that depend on
    the patient position (head or feet first, supine or prone): pass that matrix, it is not in the affine.
    Use these (not voxel indices) to evaluate shim or harmonic basis polynomials; oblique or off-centre slabs
    make index-based bases wrong."""
    if frame not in ("RAS", "LPS"):
        raise ValueError("frame must be 'RAS' or 'LPS'")
    ijk = np.indices(tuple(shape[:3]), dtype=float).reshape(3, -1)
    xyz = np.asarray(affine, float)[:3, :3] @ ijk + np.asarray(affine, float)[:3, 3:4]
    if frame == "LPS":
        xyz = xyz * np.array([[-1.0], [-1.0], [1.0]])
    if rotation is not None:
        xyz = np.asarray(rotation, float).reshape(3, 3) @ xyz
    return tuple((xyz * mm_to_m).reshape((3,) + tuple(shape[:3])))


def fieldmap_multiecho(phase, te, magnitude=None, max_abs_hz=None):
    """Field map f (Hz) from multi-echo phase with phase(TE) = phi0 + 2 pi f TE: f > 0 means the phase GROWS with TE.

    Sign: the voxel signal is taken as exp(+i 2 pi f TE). The off-resonance model exp(phase_sign 2 pi i f t) of
    mri-reconstruction/scripts/mrfoundry_reconlib.py (offres_encoding, offres_least_squares) matches this map with
    phase_sign=+1 when the echo images and the readout data come from the same demodulated signal (same reader, no
    conjugation in between); for phase images of another chain find the sign on a voxel of known offset.
    phase: radians, echo axis LAST [..., n_echo] (np.angle of the complex echo images; wrapped is fine, phi0 is
    free). te: echo times in SECONDS, any order, need not be uniform, at least two. magnitude: optional, shape of
    phase; the fit weights are magnitude**2 (pass the magnitude, not its square); zero-weight voxels return 0.
    The closest echo pair (spacing d) gives a seed, unambiguous for |f| < 1/(2 d). max_abs_hz: optional bound on
    |f| that widens this range for UNEVEN echo times: the aliases seed + k/d inside +-max_abs_hz are compared by the
    weighted coherence C(f) = |sum_e w_e exp(i (phase_e - 2 pi f TE_e))| of all echoes, and the best alias replaces
    the seed only if it raises C by more than 0.1 sum_e w_e. Why 0.1: C cannot exceed sum_e w_e, so a switch needs
    C(seed) < 0.9 sum_e w_e; for three equal echoes that is a third echo more than 0.96 rad off the line through
    the closest pair (|2 + exp(0.96i)| = 2.7); with uniform spacing and a phase noise of 0.1 rad per echo (SNR 10)
    that deviation has an SD of sqrt(6) 0.1 = 0.24 rad. Uniform or nearly uniform echo times, whose aliases are
    equally coherent, therefore keep the seed, as does a bound with no alias inside; nothing is clipped. Then the
    echoes are unwrapped in time (no spatial unwrapping) and f is the weighted least-squares slope with a free
    intercept. Returns f with the shape of phase[..., 0]."""
    if np.iscomplexobj(phase):
        raise ValueError("phase must be real radians: pass np.angle(echo_images)")
    te = np.asarray(te, float).ravel()
    ph = np.asarray(phase, float)
    if te.size < 2 or ph.ndim < 1 or ph.shape[-1] != te.size:
        raise ValueError(
            f"need at least two echoes and phase[..., n_echo] with n_echo = len(te): phase has shape "
            f"{ph.shape}, te has {te.size} values"
        )
    order = np.argsort(te)
    te = te[order]
    ph = ph[..., order]
    w = np.ones_like(ph) if magnitude is None else np.asarray(magnitude, float)[..., order] ** 2
    dte = np.diff(te)
    j = int(np.argmax(dte <= dte.min() * (1 + 1e-9)))
    d = dte[j]  # closest pair, the earliest of equal ones
    if not d > 0:
        raise ValueError("echo times must differ")
    f = np.angle(np.exp(1j * (ph[..., j + 1] - ph[..., j]))) / (2 * np.pi * d)
    if max_abs_hz is not None:
        if not max_abs_hz > 0:
            raise ValueError("max_abs_hz must be a positive number of Hz")
        zc = w * np.exp(1j * ph)

        def coh(fc):
            """Weighted coherence C(fc) of all echoes."""
            return np.abs(np.sum(zc * np.exp(-2j * np.pi * fc[..., None] * (te - te[j])), -1))

        seed, alias, best, sw_all = f, f, np.full(np.shape(f), -1.0), w.sum(-1)
        n_alias = int(np.floor(max_abs_hz * d + 0.5))
        for k in sorted(range(-n_alias, n_alias + 1), key=abs)[1:]:
            fk = seed + k / d
            ck = np.where(np.abs(fk) <= max_abs_hz, coh(fk), -1.0)
            take = ck > best + 1e-9 * sw_all
            alias, best = np.where(take, fk, alias), np.where(take, ck, best)
        f = np.where(best > coh(seed) + 0.1 * sw_all, alias, seed)  # margin: see the docstring
    unw = np.empty_like(ph)
    unw[..., 0] = ph[..., 0]
    for e in range(1, len(te)):
        pred = unw[..., 0] + 2 * np.pi * f * (te[e] - te[0])
        unw[..., e] = pred + np.angle(np.exp(1j * (ph[..., e] - pred)))
        sw = w[..., : e + 1].sum(-1)
        tb = (w[..., : e + 1] * te[: e + 1]).sum(-1) / np.where(sw > 0, sw, 1.0)
        num = (w[..., : e + 1] * (te[: e + 1] - tb[..., None]) * unw[..., : e + 1]).sum(-1)
        den = (w[..., : e + 1] * (te[: e + 1] - tb[..., None]) ** 2).sum(-1)
        f = np.where(den > 0, num / np.maximum(den, 1e-30) / (2 * np.pi), f)
    f = np.where(w.sum(-1) > 0, f, 0.0)
    return f[()] if f.ndim == 0 else f


def _kkt_terms(A, b, x, lo, hi):
    """Terms shared by the KKT checks of min ||A x - b||^2 with lo <= x <= hi
    -> (g, scale, span, at_lo, at_hi, outside): the gradient A^T (A x - b), its normalization per variable,
    the width of the bound interval that the tolerances refer to (1 for an open or narrow one), which
    variables sit at a bound, and how far each lies outside its bounds."""
    g = A.T @ (A @ x - b)
    scale = np.maximum(np.linalg.norm(A, axis=0) * max(np.linalg.norm(b), 1e-30), 1e-30)
    span = np.maximum(np.abs(hi - lo), 1.0)
    span[~np.isfinite(span)] = 1.0
    at_lo = np.isfinite(lo) & (x - lo <= 1e-7 * span)
    at_hi = np.isfinite(hi) & (hi - x <= 1e-7 * span)
    outside = np.maximum(lo - x, 0) + np.maximum(x - hi, 0)
    return g, scale, span, at_lo, at_hi, outside


def bounded_lsq_kkt(A, b, x, lower, upper, tol=1e-6):
    """Optimality (KKT) check for min ||A x - b||^2 subject to lower <= x <= upper; returns a dict with "ok".

    A (M, N), b (M,) is the TARGET (for a shim b = -field[mask], and a fitted offset is a column of ones in A),
    x (N,) the solution to test, lower/upper: scalar, (N,) or None; tol: largest allowed normalized gradient.
    Run it on ANY bounded fit you wrote yourself (shim currents, nonnegative weights, box-constrained
    parameters). With g = A^T (A x - b): free variables need g = 0, variables at the lower bound g >= 0
    and at the upper bound g <= 0; the cost must not exceed scipy's BVLS reference. Typical bugs it
    catches: solving a column-scaled problem and forgetting to unscale x, bounds applied to scaled
    variables, a sign flip in the target, early solver termination. Returns ok, max_kkt_violation,
    bound_violation, cost, reference_cost, at_lower, at_upper and reference_x (the BVLS solution)."""
    from scipy.optimize import lsq_linear

    A = np.asarray(A, float)
    b = np.asarray(b, float)
    x = np.asarray(x, float)
    lo = np.broadcast_to(np.asarray(-np.inf if lower is None else lower, float), x.shape)
    hi = np.broadcast_to(np.asarray(np.inf if upper is None else upper, float), x.shape)
    g, scale, span, at_lo, at_hi, outside = _kkt_terms(A, b, x, lo, hi)
    gn = g / scale
    free = ~(at_lo | at_hi)
    viol = np.zeros_like(gn)
    viol[free] = np.abs(gn[free])
    viol[at_lo] = np.maximum(-gn[at_lo], 0)
    viol[at_hi] = np.maximum(gn[at_hi], 0)
    ref = lsq_linear(A, b, bounds=(lo, hi), method="bvls").x
    cost, ref_cost = float(np.sum((A @ x - b) ** 2)), float(np.sum((A @ ref - b) ** 2))
    ok = bool(
        viol.max(initial=0) <= tol
        and outside.max(initial=0) <= 1e-9 * span.max()
        and cost <= ref_cost * (1 + 1e-6) + 1e-30
    )
    return {
        "ok": ok,
        "max_kkt_violation": float(viol.max(initial=0)),
        "bound_violation": float(outside.max(initial=0)),
        "cost": cost,
        "reference_cost": ref_cost,
        "at_lower": np.flatnonzero(at_lo).tolist(),
        "at_upper": np.flatnonzero(at_hi).tolist(),
        "reference_x": ref,
    }


def _total_limit_kkt(A, b, x, lo, hi, n, total, tol=1e-6):
    """KKT check of min ||A x - b||^2 with lo <= x <= hi and sum(|x[:n]|) <= total: the conditions of
    bounded_lsq_kkt with one multiplier mu >= 0 of the total limit (g_i + mu sign(x_i) replaces g_i, |g_i| <= mu
    at a zero current, mu = 0 if the limit is not reached). Same normalization and tolerances."""
    from scipy.optimize import minimize_scalar

    g, scale, span, at_lo, at_hi, outside = _kkt_terms(A, b, x, lo, hi)
    lim = np.arange(len(x)) < n
    zero = lim & (np.abs(x) <= 1e-7 * span)
    sgn = np.where(lim & ~zero, np.sign(x), 0.0)
    total_now = float(np.sum(np.abs(x[:n])))
    active = total - total_now <= 1e-7 * max(abs(total), 1.0)

    def viol(mu):
        r = g + mu * sgn
        v = np.abs(r)  # free variable: stationary
        v = np.where(at_lo, np.maximum(-r, 0), v)  # at a bound: may only push against it
        v = np.where(at_hi, np.maximum(r, 0), v)
        v = np.where(zero, np.maximum(np.abs(g) - mu, 0), v)  # zero current: |g| <= mu
        v = np.where(zero & at_lo, np.maximum(-g - mu, 0), v)  # zero current at a bound of 0
        v = np.where(zero & at_hi, np.maximum(g - mu, 0), v)
        return float(np.max(v / scale))

    mu, worst = 0.0, viol(0.0)
    if active:
        cand = np.concatenate([-g[lim & ~zero] * sgn[lim & ~zero], np.abs(g[zero])])
        cand = cand[cand > 0]
        if cand.size:
            res = minimize_scalar(
                viol,
                bounds=(0.0, float(cand.max())),
                method="bounded",
                options={"xatol": 1e-13 * float(cand.max())},
            )
            for m_ in list(cand) + [float(res.x)]:
                if viol(m_) < worst:
                    mu, worst = float(m_), viol(m_)
    over = max(total_now - total, 0.0)
    ok = bool(
        worst <= tol
        and outside.max(initial=0) <= 1e-9 * span.max()
        and over <= 1e-7 * max(abs(total), 1.0)
    )
    return {
        "ok": ok,
        "method": "KKT conditions with one multiplier for total_abs_limit",
        "max_kkt_violation": worst,
        "bound_violation": float(outside.max(initial=0)),
        "total_abs_violation": over,
        "multiplier": mu,
        "total_limit_active": bool(active),
        "at_lower": np.flatnonzero(at_lo).tolist(),
        "at_upper": np.flatnonzero(at_hi).tolist(),
    }


def shim_currents(
    field,
    mask,
    channel_maps,
    lower=None,
    upper=None,
    total_abs_limit=None,
    free_offset=True,
    weights=None,
    current_during_acquisition=None,
    max_abs=None,
    as_json=False,
):
    """Bounded least-squares shim: the currents that CANCEL field (field + sum_i c_i map_i + offset is minimized).

    field: off-resonance map (Hz or T); mask: boolean map of the same shape (the ROI); channel_maps: (C, ...)
    field per unit current of each channel, channel axis FIRST, in the unit and sign convention of field.
    Non-finite values inside the mask raise ValueError. lower, upper: current bounds (scalar or one per channel);
    a side left as None is unbounded (one warning if only one side is given); max_abs=a sets lower=-a, upper=a.
    total_abs_limit: optional limit on sum(|current|) (a shared supply); every channel's range must include 0.
    free_offset: also fit a global offset (the centre frequency), which costs no current. weights: optional map
    of the shape of field that multiplies the residual, so the squared cost is weighted by weights**2 (pass the
    magnitude image to weight by magnitude**2). Minimizes
    || weights * (field + sum_i c_i map_i + offset) ||_2 over the mask.

    Absolute currents: if the measured map already contains the field of currents I_acq that were
    on during the acquisition, pass current_during_acquisition=I_acq. The solver then minimizes
    field + sum_i (I_new_i - I_acq_i) map_i + offset and the bounds apply to the ABSOLUTE new currents
    I_new. Without it the result is the CHANGE relative to the acquisition state and the bounds apply to the change.

    Returns a dict: "currents" = "absolute_currents" (I_new), "delta_currents" (I_new - I_acq), "offset",
    "frequency_adjust" = -offset (the centre-frequency change d for the convention residual = field + ... - d),
    "kkt" (optimality report with "ok": bounded_lsq_kkt, or with total_abs_limit the same conditions with one
    multiplier for that limit; ok False means the result is not the constrained optimum), "std_before",
    "std_after", "rms_before", "rms_after" inside the mask, "at_bound" and "sum_abs_current". as_json=True
    returns lists in place of arrays, so json.dumps(result) works.
    """
    from scipy.optimize import lsq_linear, minimize

    fld = np.asarray(field, float)
    m = np.asarray(mask, bool)
    cms = [np.asarray(cm, float) for cm in channel_maps]
    if (
        m.shape != fld.shape
        or any(cm.shape != fld.shape for cm in cms)
        or (weights is not None and np.shape(weights) != fld.shape)
    ):
        raise ValueError(
            f"mask, every channel map (channel axis FIRST) and weights must have the shape of field "
            f"{fld.shape}: mask {m.shape}, first map {cms[0].shape if cms else None}, "
            f"weights {None if weights is None else np.shape(weights)}"
        )
    if max_abs is not None:
        if lower is not None or upper is not None:
            raise ValueError("give max_abs or lower/upper, not both")
        upper = np.abs(np.asarray(max_abs, float))
        lower = -upper
    elif (lower is None) != (upper is None):
        _warn(
            "WARN shim_currents: only %s is given, the other side is unbounded; max_abs=a sets lower=-a and upper=a"
            % ("upper" if lower is None else "lower")
        )
    f = fld[m]
    A = np.stack([cm[m] for cm in cms], 1)
    w = np.ones_like(f) if weights is None else np.asarray(weights, float)[m]
    if f.size == 0 or not (
        np.all(np.isfinite(f)) and np.all(np.isfinite(A)) and np.all(np.isfinite(w))
    ):
        raise ValueError(
            "the mask is empty or holds non-finite values of field, channel_maps or weights: "
            "restrict it, e.g. mask & np.isfinite(field)"
        )
    C = A.shape[1]
    i_acq = np.zeros(C)
    if current_during_acquisition is not None:
        i_acq = np.asarray(current_during_acquisition, float)
        f = f - A @ i_acq  # field with all shim channels at zero
    lo = (
        np.full(C, -np.inf)
        if lower is None
        else np.broadcast_to(np.asarray(lower, float), (C,)).copy()
    )
    hi = (
        np.full(C, np.inf)
        if upper is None
        else np.broadcast_to(np.asarray(upper, float), (C,)).copy()
    )
    Aw = A * w[:, None]
    yw = -f * w
    if free_offset:
        Aw = np.hstack([Aw, w[:, None]])
        lo, hi = np.append(lo, -np.inf), np.append(hi, np.inf)
    if total_abs_limit is None:
        sol = lsq_linear(Aw, yw, bounds=(lo, hi), method="bvls").x
    else:
        if np.any(lo[:C] > 0) or np.any(hi[:C] < 0):
            raise ValueError(
                "with total_abs_limit every channel's range [lower, upper] must include 0"
            )
        # Reduce to a small, well-scaled problem with a QR factorization, then split the
        # currents into positive and negative parts (c = p - n, p, n >= 0) so that the
        # total-current limit is linear.
        Q, Rm = np.linalg.qr(Aw)
        q = Q.T @ yw
        scale = max(float(q @ q), 1e-30)
        k = C

        def unpack(v):
            c = v[:k] - v[k : 2 * k]
            return np.append(c, v[2 * k]) if free_offset else c

        def obj(v):
            r = Rm @ unpack(v) - q
            g = Rm.T @ r / scale
            gc = g[:k]
            grad = np.concatenate([gc, -gc] + ([g[k:]] if free_offset else []))
            return 0.5 * (r @ r) / scale, grad

        bnds = [(0, max(hi[i], 0)) for i in range(k)] + [(0, max(-lo[i], 0)) for i in range(k)]
        if free_offset:
            bnds.append((None, None))
        nvar = 2 * k + (1 if free_offset else 0)
        cons = [
            {
                "type": "ineq",
                "fun": lambda v: total_abs_limit - np.sum(v[: 2 * k]),
                "jac": lambda v: np.concatenate([-np.ones(2 * k), np.zeros(nvar - 2 * k)]),
            }
        ]
        box = lsq_linear(Aw, yw, bounds=(lo, hi), method="bvls").x
        c0 = box[:C] * min(1.0, total_abs_limit / max(np.sum(np.abs(box[:C])), 1e-30))
        x0 = np.concatenate(
            [np.maximum(c0, 0), np.maximum(-c0, 0)] + ([box[C:]] if free_offset else [])
        )
        res = minimize(
            obj,
            x0,
            jac=True,
            bounds=bnds,
            constraints=cons,
            method="SLSQP",
            options={"maxiter": 2000, "ftol": 1e-15},
        )
        sol = unpack(res.x)
    cur = sol[:C]
    off = float(sol[C]) if free_offset else 0.0
    after = f + A @ cur + off
    kkt = (
        bounded_lsq_kkt(Aw, yw, sol, lo, hi)
        if total_abs_limit is None
        else _total_limit_kkt(Aw, yw, sol, lo, hi, C, total_abs_limit)
    )
    f0 = f if current_during_acquisition is None else f + A @ i_acq
    out = {
        "currents": cur,
        "absolute_currents": cur,
        "delta_currents": cur - i_acq,
        "offset": off,
        "frequency_adjust": -off,
        "kkt": kkt,
        "std_before": float(np.std(f0)),
        "std_after": float(np.std(after)),
        "rms_after_with_offset": float(np.sqrt(np.mean(after**2))),
        "rms_before": float(np.sqrt(np.mean(f0**2))),
        "rms_after": float(np.sqrt(np.mean(after**2))),
        "at_bound": [bool(np.isclose(c, lo[i]) or np.isclose(c, hi[i])) for i, c in enumerate(cur)],
        "sum_abs_current": float(np.sum(np.abs(cur))),
    }
    return _jsonable(out) if as_json else out


# ------------------------------------------------------------------------ RF exposure
def rf_energy(b1, dt):
    """Integral of |B1|^2 dt (T^2 s) of a uniformly sampled RF waveform b1 (T, real or complex), spacing dt (s)."""
    return float(np.sum(np.abs(np.asarray(b1)) ** 2) * dt)


def b1_rms(b1, dt, window_s=None, period_s=None):
    """B1 RMS (T) of a uniformly sampled waveform b1 (T, real or complex) with sample spacing dt (s).

    Default: sqrt(mean |b1|^2) over the array, so the array must hold the dead time between pulses.
    period_s: the array is ONE period of a periodic train of that period (s) and the dead time may be left out:
    sqrt(sum |b1|^2 dt / period_s); a period shorter than the array raises ValueError.
    window_s: the maximum over all sliding windows of that length (e.g. 10 s, as scanners and implant labels
    report B1+rms). With period_s the windows run over the periodic train. Without it they must lie inside the
    array: a window longer than the array returns the rms over the whole array with one warning (text starts
    with WARN) that names the length used, which is NOT the rms over window_s."""
    p = np.abs(np.asarray(b1, complex if np.iscomplexobj(b1) else float)) ** 2
    if period_s is not None:
        n_per = int(round(period_s / dt))
        if n_per < len(p):
            raise ValueError(
                f"period_s = {period_s:g} s is shorter than the waveform ({len(p) * dt:g} s)"
            )
        if window_s is None:
            return float(np.sqrt(np.sum(p) * dt / period_s))
        n = max(1, int(round(window_s / dt)))
        return float(
            np.sqrt(
                _max_window_sum(np.concatenate([p, np.zeros(n_per - len(p))]), n, repeat=True) / n
            )
        )
    if window_s is None:
        return float(np.sqrt(np.mean(p)))
    n = max(1, int(round(window_s / dt)))
    if n >= len(p):
        if n > len(p):
            _warn(
                f"WARN b1_rms: window_s = {window_s:g} s is longer than the waveform; the rms over the {len(p) * dt:g} s "
                "waveform is returned. Pass period_s= for a periodic train, or append the dead time."
            )
        return float(np.sqrt(np.mean(p)))
    return float(np.sqrt(_max_window_sum(p, n) / n))


def b1_rms_of_train(pulse_energies_T2s, period_s):
    """B1 RMS (T) of a periodic train: pulse_energies_T2s = |B1|^2 dt (T^2 s, rf_energy) of each pulse in one period_s (s)."""
    return float(np.sqrt(np.sum(pulse_energies_T2s) / period_s))


def b1_for_flip(flip_deg, duration_s, shape_integral=1.0, gamma_hz_per_t=GAMMA_BAR_1H):
    """Peak B1 (T) of the rotating field for a flip angle flip_deg (degrees) of a pulse of duration_s (s).

    shape_integral: the pulse's normalized amplitude integral (1 for a rectangular pulse; e.g. ~0.27-0.5 for
    apodized sincs: compute it from the actual shape as mean(shape)/max(shape)). gamma_hz_per_t: gamma / 2 pi
    (default GAMMA_BAR_1H; pass 42.576e6 to match numbers taken from a Pulseq file). B1 is the amplitude of the
    rotating component: a linearly polarized coil field of amplitude B (biot_savart) has only B/2 of it."""
    return np.deg2rad(flip_deg) / (2 * np.pi * gamma_hz_per_t * duration_s * shape_integral)


def sar_scale(sar_ref, b1rms_ratio=1.0, b0_ratio=1.0, b0_exponent=2.0):
    """Scale a reference SAR sar_ref (W/kg, measured or simulated for the same coil and body): SAR ~ B1rms^2 * B0^p.

    b1rms_ratio, b0_ratio: new / reference; b0_exponent p = 2 in the quasi-static regime (roughly up to
    1.5-3 T); at higher fields the effective exponent is lower and field inhomogeneity dominates: use EM
    simulation there. No helper here gives SAR in W/kg without a reference value."""
    return sar_ref * b1rms_ratio**2 * b0_ratio**b0_exponent


def iec_sar_limits(mode="normal", exposed_mass_fraction=None):
    """Volume-averaged SAR limits (W/kg) of IEC 60601-2-33 (edition 3.x), 6-minute average, as a dict.

    mode: 'normal' or 'first' (first level controlled). Keys: whole_body (2 normal, 4 first), head (3.2),
    averaging_s (360), short_term_window_s (10) and short_term_factor (2: over any 10 s the SAR must not exceed
    twice the stated limit). exposed_mass_fraction f = exposed patient mass / patient mass (0 to 1) adds
    partial_body = 10 - 8*f (normal) or 10 - 6*f (first). Local SAR (10 g; the standard applies it to local RF
    transmit coils, volume coils are held to the limits above): local_head_10g, local_trunk_10g,
    local_extremities_10g = 10, 10, 20 (normal) or 20, 20, 40 (first; 0.14.0 returned the normal-mode numbers).
    The numbers are the standard's table as reproduced in Malik et al., NMR Biomed 2015;28(3):344-352 (Table 1)
    and Tang & Yamamoto, Magn Reson Med Sci 2023;22(1):7-25 (Table 2); the standard itself was not read for
    this helper. Check the edition and amendments your institution applies; whole-body limits also assume the
    standard's environmental conditions."""
    if mode not in ("normal", "first"):
        raise ValueError("mode must be 'normal' or 'first'")
    local = (10.0, 10.0, 20.0) if mode == "normal" else (20.0, 20.0, 40.0)
    d = {
        "whole_body": 2.0 if mode == "normal" else 4.0,
        "head": 3.2,
        "local_head_10g": local[0],
        "local_trunk_10g": local[1],
        "local_extremities_10g": local[2],
        "averaging_s": 360.0,
        "short_term_window_s": 10.0,
        "short_term_factor": 2.0,
    }
    if exposed_mass_fraction is not None:
        f = float(np.clip(exposed_mass_fraction, 0, 1))
        d["partial_body"] = 10.0 - (8.0 if mode == "normal" else 6.0) * f
    return d


def time_averaged_sar(sar_series_w_per_kg, dt, window_s=360.0, outside=None):
    """Maximum sliding-window average (W/kg) of the series sar_series_w_per_kg (W/kg, not negative) sampled every dt (s).

    window_s: averaging time in s (360 for the 6-minute limits, 10 for the short-term rule). outside states the
    exposure before and after the series: None (default) uses windows inside the series, and a window longer
    than the series returns the mean over the series with one warning (text starts with WARN) that names the
    length used; "zero": no exposure outside (60 s at 3 W/kg give 0.5 W/kg over 360 s); "repeat": the series
    repeats without a gap."""
    s = np.asarray(sar_series_w_per_kg, float)
    if outside not in (None, "zero", "repeat"):
        raise ValueError("outside must be None, 'zero' or 'repeat'")
    n = max(1, int(round(window_s / dt)))
    if outside == "repeat":
        return float(_max_window_sum(s, n, repeat=True) / n)
    if n >= len(s):
        if outside == "zero":
            return float(np.sum(s) / n)
        if n > len(s):
            _warn(
                f"WARN time_averaged_sar: window_s = {window_s:g} s is longer than the series; the mean over the "
                f"{len(s) * dt:g} s series is returned. Pass outside='zero' or outside='repeat'."
            )
        return float(np.mean(s))
    return float(_max_window_sum(s, n) / n)


# ------------------------------------------------------------------ gradients and PNS
def slew_rate(g, dt):
    """Slew rate (T/m/s) of a uniformly sampled gradient waveform g (T/m), spacing dt (s); one value fewer than g."""
    return np.diff(np.asarray(g, float)) / dt


def dbdt_at_radius(slew_T_per_m_s, radius_m):
    """|dBz/dt| (T/s) at distance radius_m (m) from isocentre along a linear gradient axis, from slew_T_per_m_s (T/m/s).

    Concomitant (transverse) components and the coil's real field extent are ignored;
    IEC compliance uses the system's own dB/dt or E-field model."""
    return np.abs(slew_T_per_m_s) * radius_m


def effective_stimulus_duration(g, dt, min_step=0.0):
    """Effective stimulus durations t_s,eff (s) of the monotonic segments of a gradient waveform; (durations, max_slews).

    g: uniformly sampled gradient (T/m), spacing dt (s). A segment is a run in which the sample differences keep
    one sign; a plateau inside a run does not end it. t_s,eff = peak-to-peak change of the segment divided by its
    maximum |dG/dt| (IEC 60601-2-33 definition applied to G; the same ratio holds for dB/dt at a fixed position).
    Returns (durations in s, maximum slew of each segment in T/m/s). min_step (T/m): sample differences up to
    this size count as flat; the default 0 lets ripple or rounding noise of any size split a ramp into many
    short segments, so pass a step above that noise for a measured or rastered waveform."""
    g = np.asarray(g, float)
    s = np.diff(g) / dt
    sign = np.sign(s) if not min_step else np.where(np.abs(np.diff(g)) <= min_step, 0.0, np.sign(s))
    out, peaks, start = [], [], 0
    for i in range(1, len(s) + 1):
        if i == len(s) or (sign[i] != sign[start] and sign[i] != 0):
            seg = s[start:i]
            if np.any(sign[start:i] != 0):
                pk = np.max(np.abs(seg))
                out.append(abs(np.sum(seg) * dt) / pk)
                peaks.append(pk)
            start = i
    return np.array(out), np.array(peaks)


def pns_threshold_dbdt(ts_eff_s, rheobase_T_per_s=20.0, chronaxie_s=0.36e-3):
    """Hyperbolic strength-duration threshold dB/dt = rb (1 + c / ts_eff) (T/s) for a stimulus duration ts_eff_s (s).

    rheobase_T_per_s (rb) is a dB/dt in T/s at the place of stimulation; as a slew rate it is rb / r (T/m/s) at
    distance r (m) from isocentre, the unit that check_exported_seq.py --pns-rheobase takes. chronaxie_s (c) in s.
    Defaults are the IEC 60601-2-33 whole-body-gradient values (rb = 20 T/s, c = 0.36 ms); the E-field form uses
    rb = 2.2 V/m. Two definitions of the duration are in use: IEC (effective_stimulus_duration) takes
    T = peak-to-peak change / maximum slew of a monotonic segment; the ramp form takes T = the ramp duration that
    check_exported_seq.py reports (see its docstring). Both give the fraction
    |dG| r / (rb (T + c)): equal on one straight ramp, the IEC form larger on any other ramp shape. Real PNS
    thresholds depend on the coil and body model: use measured or vendor (e.g. SAFE) models when available."""
    ts = np.asarray(ts_eff_s, float)
    return rheobase_T_per_s * (1 + chronaxie_s / ts)


def iec_dbdt_limit(ts_eff_s, mode="normal", **kw):
    """IEC 60601-2-33 dB/dt limit (T/s): 0.8 (mode 'normal') or 1.0 ('first') times pns_threshold_dbdt(ts_eff_s, **kw).

    kw: rheobase_T_per_s, chronaxie_s. Fraction of the limit at distance r (m) from isocentre:
    ts, pk = effective_stimulus_duration(g, dt); np.max(dbdt_at_radius(pk, r) / iec_dbdt_limit(ts, mode)).
    Another mode raises ValueError."""
    if mode not in ("normal", "first"):
        raise ValueError("mode must be 'normal' or 'first'")
    frac = {"normal": 0.8, "first": 1.0}[mode]
    return frac * pns_threshold_dbdt(ts_eff_s, **kw)


# ------------------------------------------------------------------ noise and SNR
def noise_covariance(noise):
    """Receiver noise covariance Psi = E[n n^H] (C x C) from noise-only samples (C, N), coils FIRST.

    The mean of each coil is removed. Psi_ii is the complex variance, twice the variance of one real component.
    Raises ValueError unless noise is 2-D with at least as many samples as coils (an (N, C) array would return
    an N x N matrix): pass noise.reshape(C, -1), or noise.T for samples-first data."""
    n = np.asarray(noise)
    if n.ndim != 2 or n.shape[0] > n.shape[1]:
        raise ValueError(
            f"noise must be (coils, samples) with coils first and samples >= coils; got shape {n.shape}"
        )
    n = n - n.mean(axis=1, keepdims=True)
    return (n @ n.conj().T) / n.shape[1]


def prewhitening_matrix(psi):
    """W with W Psi W^H = I (W = inverse Cholesky factor of the C x C noise covariance psi).

    Apply it over the coil axis with prewhiten(data, psi); W @ data is right only for 2-D data (C, N), because
    matmul acts on the last two axes of (C, ny, nx) data. Raises ValueError if psi is not square 2-D."""
    psi = np.asarray(psi)
    if psi.ndim != 2 or psi.shape[0] != psi.shape[1]:
        raise ValueError(f"psi must be a square (coils, coils) matrix; got shape {psi.shape}")
    L = np.linalg.cholesky(psi)
    return np.linalg.inv(L)


def prewhiten(data, psi):
    """Prewhitened coil data: prewhitening_matrix(psi) applied over coil axis 0 of data (C, ...).

    data: k-space or images with any number of further axes; psi (C, C): noise covariance of the same data
    (noise_covariance). The result has the shape of data and identity noise covariance (complex variance 1 per
    coil). Raises ValueError if the first axis of data is not the coil axis of psi."""
    d = np.asarray(data)
    W = prewhitening_matrix(psi)
    if d.ndim < 1 or d.shape[0] != W.shape[0]:
        raise ValueError(f"coil axis must be first: data has shape {d.shape}, psi {W.shape}")
    return np.tensordot(W, d, axes=(1, 0))


def rss_combine(coil_images, axis=0):
    """Root-sum-of-squares combination sqrt(sum_c |x_c|^2) of coil_images over the coil axis (default 0)."""
    return np.sqrt(np.sum(np.abs(coil_images) ** 2, axis=axis))


def roemer_combine(coil_images, sens, psi=None, snr_units=False):
    """Optimal (Roemer) combination s^H Psi^-1 x / sqrt(s^H Psi^-1 s), coil axis 0; output noise has complex variance 1.

    coil_images (C, ...) complex; sens (C, ...) coil sensitivities of the same shape; psi (C, C): noise covariance
    E[n n^H] of the same data (noise_covariance; None = identity). Default: the real and the imaginary part of
    the output noise each have SD 1/sqrt(2), so |output| = SNR / sqrt(2) when SNR means signal over the SD of one
    real noise component. snr_units=True multiplies by sqrt(2): the real part of the noise then has SD 1 and
    |output| is that SNR. This is the convention of snr_units_image in
    mri-reconstruction/scripts/mrfoundry_rawrecon.py (Kellman & McVeigh 2005), to which the default has the
    factor 1/sqrt(2). Voxels of zero sensitivity return 0."""
    x = np.asarray(coil_images)
    s = np.asarray(sens)
    C = x.shape[0]
    P = np.eye(C) if psi is None else np.asarray(psi)
    Pi = np.linalg.inv(P)
    xs = x.reshape(C, -1)
    ss = s.reshape(C, -1)
    num = np.einsum("cn,cd,dn->n", ss.conj(), Pi, xs)
    den = np.sqrt(np.real(np.einsum("cn,cd,dn->n", ss.conj(), Pi, ss)))
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(den > 0, num / den, 0)
    out = out.reshape(x.shape[1:])
    return np.sqrt(2.0) * out if snr_units else out


def snr_scale(
    snr_ref,
    b0_ratio=1.0,
    voxel_volume_ratio=1.0,
    time_ratio=1.0,
    bandwidth_ratio=1.0,
    b0_exponent=1.0,
):
    """Scale a reference SNR snr_ref: SNR ~ B0^p * voxel volume * sqrt(total readout time); ratios are new / reference.

    b0_ratio, voxel_volume_ratio; the total sampling time ~ averages * phase encodes / bandwidth per pixel
    (time_ratio, bandwidth_ratio).
    b0_exponent p ~ 1 above ~0.5 T where body noise dominates; at very low field, coil noise dominates and
    p ~ 7/4 (Hoult & Richards). Coil, relaxation and sequence changes are not included."""
    return (
        snr_ref * b0_ratio**b0_exponent * voxel_volume_ratio * np.sqrt(time_ratio / bandwidth_ratio)
    )


def thermal_noise_vrms(resistance_ohm, temperature_k, bandwidth_hz):
    """RMS thermal noise voltage sqrt(4 k T R B) (V) of a resistance (open circuit).

    resistance_ohm (ohm), temperature_k (K), bandwidth_hz (Hz, the noise bandwidth); k = K_BOLTZMANN.
    Johnson JB, Phys Rev 1928;32:97; Nyquist H, Phys Rev 1928;32:110."""
    return np.sqrt(
        4 * K_BOLTZMANN * np.asarray(temperature_k, float) * resistance_ohm * bandwidth_hz
    )


def cascade_noise_figure(gains_db, nf_db):
    """Noise figure (dB) of a receive chain by Friis' formula F = F1 + (F2 - 1)/G1 + (F3 - 1)/(G1 G2) + ...

    gains_db, nf_db: available power gain and noise figure of each stage in dB, first stage first, same length
    (a cable or switch with loss L dB at 290 K is a stage with gain -L and noise figure L). Returns the noise
    figure of the chain in dB, the SNR it costs. Friis HT, Proc IRE 1944;32:419-422."""
    g = 10 ** (np.asarray(gains_db, float) / 10)
    f = 10 ** (np.asarray(nf_db, float) / 10)
    if g.ndim != 1 or g.shape != f.shape or g.size == 0:
        raise ValueError("gains_db and nf_db must be 1-D with one value per stage")
    return float(10 * np.log10(f[0] + np.sum((f[1:] - 1) / np.cumprod(g[:-1]))))
