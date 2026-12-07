"""MRFoundry quantitative-mapping helpers: relaxometry fits, ASL and DCE models, closed-form signals for checks.

Conventions of every helper: the contrast axis (echo, TI, flip angle, delay, frame) is the LAST axis, [..., n_contrast]
(fatwater_lib has it first); times are in SECONDS and angles in DEGREES unless the docstring says "any time unit" (the
result is then in the unit of the input); noise_sigma is the SD of ONE real component of the combined image; fits are
vectorized over voxels, need no initial guess and return NaN outside the mask. A contrast axis in the wrong place, too
few samples, a fraction given in percent and an ASL time in milliseconds raise ValueError naming what is expected;
times that look like two units in a helper that uses only their ratio (IR, EPG, M0, SPGR) give a warning.
Before trusting a map, simulate YOUR acquisition on known values by a route that shares no code with the fit (closed
form, quadrature, Bloch or EPG simulation of the exact timing) and check that the fit recovers them; if a closed-form
model is biased for your timing, fit simulated signals with fit_dictionary. Examples: test_qmri_fit.py.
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


def _flat(images, mask):
    im = np.asarray(images)
    sh = im.shape[:-1]
    m = np.ones(sh, bool) if mask is None else np.asarray(mask, bool)
    return im.reshape(-1, im.shape[-1]), m.ravel(), sh


def _last_axis(where, images, n, what):
    """ValueError naming the layout when the last axis of images does not hold the n contrasts."""
    sh = np.shape(images)
    if len(sh) == 0 or sh[-1] != n:
        raise ValueError(
            f"{where}: the array has shape {sh} and {what} has {n} entries; the {what} axis must be the LAST axis, "
            f"[..., n_{what}] (np.moveaxis(array, 0, -1) if it is first)"
        )


def _seconds(where, limit, **times):
    """ValueError when a time exceeds limit (s): no protocol reaches it, so the value was given in milliseconds."""
    for name, v in times.items():
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        if v.size and v.max() > limit:
            raise ValueError(
                f"{where}: {name} = {v.max():g} is above {limit:g} s; {name} is in seconds (divide milliseconds by 1000)"
            )


def _fraction(where, **values):
    """ValueError when a fraction is outside (0, 1], for example given in percent."""
    for name, v in values.items():
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        if v.size and (v.min() <= 0 or v.max() > 1):
            raise ValueError(
                f"{where}: {name} = {v.max() if v.max() > 1 else v.min():g} must be in (0, 1] (a fraction, not percent)"
            )


def fit_monoexp(te, images, mask=None, iters=20, noise_sigma=None, n_channels=1, floor="root"):
    """T2 or T2* (R2* = 1 / T2*) from multi-echo magnitudes [..., n_echo]: returns (S0, T2), T2 in the unit of te.
    te [n_echo] in any time unit; images: echo axis LAST, magnitudes are taken; mask [...] (NaN outside). Model
    S0 exp(-te / T2): log-linear start weighted by S^2, then iters Gauss-Newton steps on the magnitude. A voxel whose
    samples are all zero returns NaN. Tissue with fat: R2* from fit_fat_water()['r2s'] (fatwater_lib), not from here.
    Low SNR at late echoes lengthens T2. Pass noise_sigma (SD of ONE real noise component; scalar or map [...]; 1
    after snr_units_image, or from pseudo_replica(..., per_component=True)) and n_channels: 1 for a phase-preserving
    combination (sense_combine,
    sigma of the combined image); the number of channels for root-sum-of-squares (sigma of one real component of each
    prewhitened channel). floor='power' then fits M^2 against f^2 + 2 n_channels sigma^2, the exact second moment,
    with weights 1 / Var(M^2) (Miller and Joseph, Magn Reson Imaging 1993; Constantinides et al., MRM 1997): use it.
    floor='root' (default, the 0.14.0 values) fits M against sqrt(f^2 + 2 n_channels sigma^2), which over-corrects:
    median T2 error at last-echo SNR 3 on one channel: +3 % without sigma, -3 % with 'root', -0.5 % with 'power'."""
    te = np.asarray(te, float)
    _last_axis("fit_monoexp", images, len(te), "echo")
    if floor not in ("root", "power"):
        raise ValueError("fit_monoexp: floor must be 'root' or 'power'")
    Y, m, sh = _flat(np.abs(images), mask)
    S0 = np.full(len(Y), np.nan)
    T2 = S0.copy()
    y = np.clip(Y[m], 1e-12, None)
    c = None
    if noise_sigma is not None:
        sig = (
            np.broadcast_to(np.asarray(noise_sigma, float), sh).reshape(-1)[m]
            if np.ndim(noise_sigma)
            else np.full(len(y), float(noise_sigma))
        )
        c = (2.0 * n_channels * sig**2)[:, None]
        y0 = np.sqrt(np.clip(y**2 - c, (0.05 * y) ** 2, None))
    else:
        y0 = y
    w = y0**2
    A = np.stack([np.ones_like(te), -te], 1)
    L = np.log(y0)
    ATA = np.einsum("ve,ei,ej->vij", w, A, A)
    ATb = np.einsum("ve,ei,ve->vi", w, A, L)
    p = np.linalg.solve(ATA, ATb[..., None])[..., 0]
    s0 = np.exp(p[:, 0])
    r2 = np.clip(p[:, 1], 1e-6, None)
    for _ in range(iters):
        e = np.exp(-np.outer(r2, te))
        f = s0[:, None] * e
        J = np.stack([e, -te * f], 2)
        if c is not None and floor == "power":
            J = J * (2 * f)[..., None]
            r = y**2 - (f**2 + c)
            # proportional to 1 / Var(M^2)
            wt = 1.0 / ((2.0 / n_channels) * f**2 + c / n_channels + 1e-300)
            H = np.einsum("ve,vei,vej->vij", wt, J, J)
            g = np.einsum("ve,vei,ve->vi", wt, J, r)
            # damped step
            H = H + (1e-3 * np.einsum("vii->vi", H))[:, :, None] * np.eye(2) + 1e-300 * np.eye(2)
            d = np.linalg.solve(H, g[..., None])[..., 0]
            # bounded step
            d = np.stack(
                [np.clip(d[:, 0], -0.5 * s0, 0.5 * s0), np.clip(d[:, 1], -0.5 * r2, 0.5 * r2)], 1
            )
        else:
            if c is not None:
                mod = np.sqrt(f**2 + c)
                J = J * (f / mod)[..., None]
                r = y - mod
            else:
                r = y - f
            H = np.einsum("vei,vej->vij", J, J) + 1e-12 * np.eye(2)
            g = np.einsum("vei,ve->vi", J, r)
            d = np.linalg.solve(H, g[..., None])[..., 0]
        s0 = np.clip(s0 + d[:, 0], 1e-12, None)
        r2 = np.clip(r2 + d[:, 1], 1e-6, None)
    empty = ~np.any(Y[m] > 0, 1)  # background: no value, not T2 = 1e6
    S0[m] = np.where(empty, np.nan, s0)
    T2[m] = np.where(empty, np.nan, 1 / r2)
    return S0.reshape(sh), T2.reshape(sh)


def _grid_ls(Y, basis_t):
    """For each candidate (rows of basis_t: n_grid x n_contrast exponentials) fit a + b*basis by LS; return SSE [v, g], a, b."""
    xm = basis_t.mean(1, keepdims=True)
    xc = basis_t - xm
    sxx = (xc**2).sum(1)
    ym = Y.mean(1, keepdims=True)
    yc = Y - ym
    sxy = yc @ xc.T
    b = sxy / sxx[None]
    a = ym - b * xm.T
    sse = (yc**2).sum(1, keepdims=True) - b * sxy
    return sse, a, b


def fit_inversion_recovery(
    ti, images, mask=None, t1_range=(0.02, 6.0), n_grid=1200, magnitude=None
):
    """T1 from inversion recovery [..., n_ti], S = a + b exp(-ti / T1): returns (T1, a, b), T1 in the unit of ti and t1_range.
    ti [n_ti] in any time unit (at least 4 for magnitude data, 3 for signed or complex data); images: TI axis LAST;
    mask [...] (NaN outside); t1_range = (lowest, highest) T1 of the n_grid-point log grid, in the unit of ti (the
    default 0.02 to 6.0 means seconds). Three parameters: imperfect inversion and incomplete recovery are absorbed in
    a and b; exact only if every inversion starts from the same longitudinal state. Grid search in T1 with closed-form
    a, b. magnitude=None decides from the dtype (complex: signed fit); magnitude=False fits real data as signed.
    Complex input: each voxel is rotated onto the principal axis of its samples, angle 0.5 arg(sum S^2), the real
    part is fitted and the sign is chosen so that a >= 0 (no sample has to be past the null). Magnitude input:
    polarity restoration (Barral et al., MRM 2010): the signs of the first k samples are flipped for every k and the
    best fit is kept.
    A T1 at an end of t1_range is a bound, not a value: a warning gives the number of such voxels. Another warning
    is given when every ti lies above or below t1_range (two units: T1 is then NaN or the grid end).
    Raises for a TI axis that is not last and for fewer TIs than stated above."""
    ti = np.asarray(ti, float)
    im = np.asarray(images)
    _last_axis("fit_inversion_recovery", im, len(ti), "ti")
    magnitude = (not np.iscomplexobj(im)) if magnitude is None else magnitude
    if len(ti) < (4 if magnitude else 3):
        raise ValueError(
            f"fit_inversion_recovery: {len(ti)} inversion times; needs at least 4 for magnitude data (T1, a, b and the "
            "polarity) and at least 3 for signed or complex data"
        )
    if ti.min() > t1_range[1] or ti.max() < t1_range[0]:
        warnings.warn(
            f"fit_inversion_recovery: ti spans {ti.min():g} to {ti.max():g}, outside t1_range {tuple(t1_range)}; t1_range is "
            "in the unit of ti (for ti in ms pass t1_range in ms, for example (20, 6000))"
        )
    order = np.argsort(ti)
    ti = ti[order]
    im = im[..., order]
    Y, m, sh = _flat(im, mask)
    Y = Y[m]
    if not magnitude:
        Y = (
            Y * np.exp(-0.5j * np.angle(np.sum(Y * Y, 1, keepdims=True)))
        ).real  # principal axis of the samples
    else:
        Y = np.abs(Y)
    grid = np.geomspace(*t1_range, n_grid)
    E = np.exp(-ti[None, :] / grid[:, None])
    best = np.full(len(Y), np.inf)
    T1 = np.full(len(Y), np.nan)
    A = T1.copy()
    B = T1.copy()
    flips = range(len(ti) + 1) if magnitude else [0]
    for k in flips:
        Z = Y.copy()
        Z[:, :k] *= -1
        sse, a, b = _grid_ls(Z, E)
        i = np.argmin(sse, 1)
        s = sse[np.arange(len(Z)), i]
        upd = s < best
        best[upd] = s[upd]
        T1[upd] = grid[i[upd]]
        A[upd] = a[np.arange(len(Z)), i][upd]
        B[upd] = b[np.arange(len(Z)), i][upd]
    if not magnitude:
        neg = A < 0
        A[neg] = -A[neg]
        B[neg] = -B[neg]  # a = signal at TI -> infinity >= 0
    n_edge = int(np.sum((T1 == grid[0]) | (T1 == grid[-1])))
    if n_edge:
        warnings.warn(
            f"fit_inversion_recovery: T1 is at an end of t1_range {tuple(t1_range)} in {n_edge} of {len(T1)} voxels "
            "(a bound, not a value; t1_range is in the unit of ti)"
        )
    out = [np.full(len(m), np.nan) for _ in range(3)]
    for o, v in zip(out, (T1, A, B)):
        o[m] = v
    return tuple(o.reshape(sh) for o in out)


def fit_vfa(flip_deg, tr, images, mask=None, b1=1.0):
    """T1 from spoiled-GRE variable flip angles [..., n_flip] (DESPOT1): returns (T1, M0), T1 in the unit of tr.
    flip_deg [n_flip] nominal flip angles in DEGREES; tr = repetition time in any time unit; images: flip-angle axis
    LAST, magnitudes are taken; mask [...] (NaN outside); b1 = actual / nominal flip angle, scalar or map [...].
    Unweighted line fit of S / sin(a) = E1 S / tan(a) + M0 (1 - E1), E1 = exp(-tr / T1). Assumes ideal spoiling;
    check with a Bloch simulation of your sequence (RF spoiling is not ideal). Raises for fewer than 2 flip angles
    and when every flip angle is below 1.6 (radians: 1.6 rad is above 90 degrees)."""
    fl = np.asarray(flip_deg, float)
    _last_axis("fit_vfa", images, len(fl), "flip")
    if len(fl) < 2 or fl.max() < 1.6:
        raise ValueError(
            f"fit_vfa: flip_deg = {fl.tolist()}; needs two or more flip angles in DEGREES (all below 1.6 looks like radians)"
        )
    Y, m, sh = _flat(np.abs(images), mask)
    b1v = np.broadcast_to(np.asarray(b1, float), sh).reshape(-1, 1)  # scalar or per-voxel B1 scale
    aa = (np.deg2rad(fl)[None, :] * b1v)[m]
    y = Y[m]
    x = y / np.tan(aa)
    z = y / np.sin(aa)
    xm = x.mean(1)
    zm = z.mean(1)
    slope = ((x - xm[:, None]) * (z - zm[:, None])).sum(1) / ((x - xm[:, None]) ** 2).sum(1)
    icpt = zm - slope * xm
    T1 = np.full(len(m), np.nan)
    M0 = T1.copy()
    e1 = np.clip(slope, 1e-9, 1 - 1e-9)
    T1[m] = -tr / np.log(e1)
    M0[m] = icpt / (1 - e1)
    return T1.reshape(sh), M0.reshape(sh)


def _product_grid(P):
    """Node indices [n_entry, n_param], sizes, node values per column and the entry at every node of a product grid
    (each combination of the column values of params exactly once); ValueError otherwise."""
    inv, dims, vals = [], [], []
    for k in range(P.shape[1]):
        u, iv = np.unique(P[:, k], return_inverse=True)
        inv.append(np.reshape(iv, -1))
        dims.append(len(u))
        vals.append(u)
    flat = (
        np.ravel_multi_index(inv, dims) if int(np.prod(dims)) == len(P) else np.zeros(len(P), int)
    )
    if len(np.unique(flat)) != len(P):
        raise ValueError(
            f"fit_dictionary: interpolate=True needs a product grid (every combination of the column values of params exactly "
            f"once); params has {len(P)} entries and {dims} distinct values per column"
        )
    entry = np.empty(len(P), int)
    entry[flat] = np.arange(len(P))
    return np.stack(inv, 1), np.array(dims), vals, entry


def _refine_on_grid(score, i, grid):
    """Parameter values at the minimum of a quadratic (with cross terms) fitted to the cost -score^2 on the 3-node
    stencil per axis around the best node i (moved inward at a grid edge), in node-index coordinates; the minimum is
    kept inside the stencil. Voxels whose cost is not convex there, and axes with fewer than 3 nodes, keep the node."""
    inv, dims, vals, entry = grid
    mi = inv[i]
    rows = np.arange(len(i))
    pos = mi.astype(float)
    ax = [k for k in range(len(dims)) if dims[k] >= 3]
    n = len(ax)
    if n and len(i):
        ctr = mi.copy()
        ctr[:, ax] = np.clip(mi[:, ax], 1, dims[ax] - 2)
        offs = np.indices((3,) * n).reshape(n, -1).T - 1  # [3^n, n] node offsets
        pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
        X = np.stack(
            [np.ones(len(offs))]
            + [offs[:, a] for a in range(n)]
            + [0.5 * offs[:, a] ** 2 for a in range(n)]
            + [offs[:, a] * offs[:, b] for a, b in pairs],
            1,
        )
        F = np.empty((len(i), len(offs)))
        for j, o in enumerate(offs):
            mj = ctr.copy()
            mj[:, ax] += o
            F[:, j] = -(score[rows, entry[np.ravel_multi_index(tuple(mj.T), dims)]] ** 2)
        co = F @ np.linalg.pinv(X).T
        g = co[:, 1 : 1 + n]
        H = np.zeros((len(i), n, n))
        for a in range(n):
            H[:, a, a] = co[:, 1 + n + a]
        for j, (a, b) in enumerate(pairs):
            H[:, a, b] = H[:, b, a] = co[:, 1 + 2 * n + j]
        ok = np.linalg.eigvalsh(H).min(1) > 0
        d = np.clip(-np.linalg.solve(H[ok], g[ok][..., None])[..., 0], -1, 1)
        new = pos[:, ax]
        new[ok] = ctr[ok][:, ax] + d
        pos[:, ax] = new
    return np.stack(
        [np.interp(pos[:, k], np.arange(dims[k]), vals[k]) for k in range(len(dims))], 1
    )


def fit_dictionary(
    images,
    dictionary,
    params,
    mask=None,
    noise_sigma=None,
    n_channels=1,
    interpolate=False,
    chunk=None,
):
    """Match curves [..., n_contrast] to dictionary rows up to a scale: returns (params [..., n_param], scale [...],
    correlation [...]) of the nearest node unless interpolate=True; do not write a per-voxel refinement.
    images: contrast axis LAST, in the order of the columns of dictionary [n_entry, n_contrast]; params [n_entry] or
    [n_entry, n_param], any unit (returned as given); mask [...] (NaN outside). Use it when a closed-form model does
    not describe the acquisition: simulate the exported sequence (or a validated signal model) over a parameter grid.
    Complex curves are matched with a complex scale.
    Magnitude data at low SNR: pass noise_sigma and n_channels exactly as for fit_monoexp (SD of ONE real noise
    component, scalar or map [...]; n_channels = 1 for a phase-preserving combination; the number of channels for
    root-sum-of-squares, with sigma of one real component of each prewhitened channel). The match is then done on
    squared magnitudes minus 2 n_channels sigma^2 (E[M^2] = A^2 + 2 n_channels sigma^2), so the noise floor of late
    echoes or long TIs does not bias the fit (T2 too long, T1 too short).
    interpolate=True: params must be a product grid (each combination of its column values once, any order, as
    epg_t2_dictionary builds). A quadratic with cross terms is fitted to the squared-error cost at the best node and
    its neighbours (3 nodes per parameter, node-index coordinates) and the parameters are taken at its minimum,
    at most one node from the best one; a truth outside the grid returns the edge value. A voxel whose cost is not
    convex there keeps the node value; scale and correlation stay those of the best node.
    chunk = voxels per block (None: all at once, n_voxel x n_entry values in memory). A voxel of zeros or with a
    non-finite sample returns NaN for every parameter."""
    D = np.asarray(dictionary)
    P = np.asarray(params).reshape(len(D), -1)
    if D.ndim != 2:
        raise ValueError(
            f"fit_dictionary: dictionary has shape {D.shape}; expected [n_entry, n_contrast]"
        )
    _last_axis("fit_dictionary", images, D.shape[1], "contrast")
    Y, m, sh = _flat(np.asarray(images), mask)
    y = Y[m]
    grid = _product_grid(np.asarray(P, float)) if interpolate else None
    if noise_sigma is not None:
        sig = np.broadcast_to(np.asarray(noise_sigma, float), sh).reshape(-1)[m]
        D2 = np.abs(D) ** 2
        nD = np.linalg.norm(D2, axis=1)
        Dm = (D2 / nD[:, None]).T
    else:
        Dn = D / np.linalg.norm(D, axis=1, keepdims=True)
        Dm = Dn.conj().T if np.iscomplexobj(D) or np.iscomplexobj(y) else Dn.T
    step = max(len(y), 1) if chunk is None else max(int(chunk), 1)
    SC, CO, PV = [], [], []
    for s in range(0, max(len(y), 1), step):
        yb = y[s : s + step]
        rows = np.arange(len(yb))
        if noise_sigma is not None:
            # unbiased estimate of the noise-free power
            z = np.abs(yb) ** 2 - 2 * n_channels * sig[s : s + step, None] ** 2
            c = z @ Dm  # projections; scale^2 = c / nD
            score = np.where(c > 0, c, 0.0)  # SSE = |z|^2 - c^2 (only for c > 0)
            i = np.argmax(score, 1)
            ci = c[rows, i]
            corr = ci / np.maximum(np.linalg.norm(z, axis=1), 1e-30)
            scale = np.sqrt(np.maximum(ci, 0) / nD[i])
        else:
            c = yb @ Dm
            score = np.abs(c)
            i = np.argmax(score, 1)
            corr = score[rows, i] / np.linalg.norm(yb, axis=1)
            scale = c[rows, i] / np.linalg.norm(D[i], axis=1)
        SC.append(scale)
        CO.append(corr)
        PV.append(_refine_on_grid(score, i, grid) if interpolate else P[i])
    scale = np.concatenate(SC)
    corr = np.concatenate(CO)
    pv = np.array(np.concatenate(PV), float)
    # nothing to match: not the first dictionary entry
    pv[~np.isfinite(y).all(1) | (y == 0).all(1)] = np.nan
    bp = np.full((len(m), P.shape[1]), np.nan)
    bp[m] = pv
    sc = np.full(len(m), np.nan, dtype=np.asarray(scale).dtype)
    sc[m] = scale
    co = np.full(len(m), np.nan)
    co[m] = corr
    return bp.reshape(sh + (P.shape[1],)), sc.reshape(sh), co.reshape(sh)


# ---- closed-form / steady-state signals for checking simulations -------------------------------------------
def ernst_signal(flip_deg, tr, t1, te=0.0, t2=np.inf, m0=1.0):
    """Ideally spoiled GRE steady-state signal m0 sin(a)(1 - E1)/(1 - cos(a) E1) exp(-te / t2); tr, t1, te, t2 in one time unit.
    a = flip_deg in DEGREES, E1 = exp(-tr / t1); arrays broadcast. Real RF spoiling deviates: compare with a Bloch
    simulation."""
    a = np.deg2rad(flip_deg)
    e1 = np.exp(-tr / t1)
    return m0 * np.sin(a) * (1 - e1) / (1 - np.cos(a) * e1) * np.exp(-te / t2)


def ir_signal(ti, t1, m0=1.0, inversion_efficiency=1.0, recovery=np.inf, tr=None):
    """Mz at ti after an inversion, m0 - (m0 + inversion_efficiency Mz(0-)) exp(-ti / t1); ti, t1, recovery, tr in one time unit.
    Mz(0-) = m0 (1 - exp(-recovery / t1)) is the state before the inversion: recovery = time from the previous
    saturating readout to the inversion, which is TR - TI for one 90-degree readout per TR (default: full recovery).
    Do not pass TR as recovery: pass tr= (repetition time of the inversions) and recovery is tr - ti for each sample.
    Single readout, no other saturation; arrays broadcast."""
    if tr is not None:
        if not np.all(np.isinf(np.asarray(recovery, float))):
            raise ValueError("ir_signal: pass recovery or tr, not both")
        recovery = np.asarray(tr, float) - np.asarray(ti, float)
        if np.any(recovery < 0):
            raise ValueError(
                "ir_signal: tr is shorter than ti; tr is the repetition time of the inversions, in the unit of ti"
            )
    mz0 = m0 * (1 - np.exp(-recovery / t1))
    return m0 - (m0 + inversion_efficiency * mz0) * np.exp(-np.asarray(ti) / t1)


def bssfp_signal(
    flip_deg, tr, t1, t2, te=None, off_resonance_hz=0.0, phase_cycle_deg=180.0, m0=1.0
):
    """Complex steady-state bSSFP signal at te after an RF pulse (default te = tr / 2); tr, te, t1, t2 in seconds.
    flip_deg and phase_cycle_deg (RF phase increment per TR) in degrees; t1, t2, off_resonance_hz may be arrays
    (broadcast). Phase convention: off-resonance turns the transverse magnetization as exp(-i 2 pi off_resonance_hz t),
    the opposite of a field map defined by phase = +2 pi f TE (sign=1 of fatwater_lib, multiecho_field_hz of qsm_lib):
    pass off_resonance_hz = -f for such a map. The receiver is demodulated with the RF phase. Solves the Bloch fixed
    point of hard-pulse RF + free precession (no closed-form shortcut). On resonance with 180-degree phase cycling the
    magnitude at te = 0 equals m0 sin(a)(1-E1)/(1-(E1-E2)cos(a)-E1E2)."""
    te = tr / 2 if te is None else te
    a = np.deg2rad(flip_deg)
    t1, t2, df = np.broadcast_arrays(
        np.asarray(t1, float), np.asarray(t2, float), np.asarray(off_resonance_hz, float)
    )

    def free(t, t1, t2, df):
        """Precession and relaxation of one voxel over t: (3 x 3 matrix, recovery term)."""
        e1, e2, th = np.exp(-t / t1), np.exp(-t / t2), 2 * np.pi * df * t
        c, s = np.cos(th), np.sin(th)
        return np.array([[e2 * c, e2 * s, 0], [-e2 * s, e2 * c, 0], [0, 0, e1]]), np.array(
            [0, 0, m0 * (1 - e1)]
        )

    def rf(phi):
        """Rotation by the flip angle about the transverse axis at angle phi."""
        cp, sp = np.cos(phi), np.sin(phi)
        ca, sa = np.cos(a), np.sin(a)
        Rz = np.array([[cp, -sp, 0], [sp, cp, 0], [0, 0, 1]])
        Rx = np.array([[1, 0, 0], [0, ca, sa], [0, -sa, ca]])
        return Rz @ Rx @ Rz.T

    out = np.empty(t1.shape, complex)
    for idx in np.ndindex(t1.shape):
        voxel = t1[idx], t2[idx], df[idx]
        P, b = free(tr, *voxel)
        dphi = np.deg2rad(phase_cycle_deg)
        rf_0 = rf(0.0)
        # two-TR period starting just before an RF of phase 0: M -> R(0) -> free -> R(dphi) -> free
        M1 = P @ rf_0
        M2 = P @ rf(dphi)
        Mtot = M2 @ M1
        btot = M2 @ b + b  # relaxation source terms of both TRs
        Mminus = np.linalg.solve(np.eye(3) - Mtot, btot)  # just before the phase-0 RF
        Mplus = rf_0 @ Mminus
        Pte, bte = free(te, *voxel)
        Mte = Pte @ Mplus + bte
        out[idx] = Mte[0] + 1j * Mte[1]
    return out if out.shape else out[()]


# ---- multi-echo spin echo with imperfect refocusing (extended phase graphs) --------------------------------
def _rot(a, phi):
    """EPG mixing coefficients of an RF pulse of flip a (rad, array) and phase phi: 3 x 3 nested list of arrays."""
    c2, s2, s = np.cos(a / 2) ** 2, np.sin(a / 2) ** 2, np.sin(a)
    return [
        [c2, np.exp(2j * phi) * s2, -1j * np.exp(1j * phi) * s],
        [np.exp(-2j * phi) * s2, c2, 1j * np.exp(-1j * phi) * s],
        [-0.5j * np.exp(-1j * phi) * s, 0.5j * np.exp(1j * phi) * s, np.cos(a) + 0j],
    ]


def epg_cpmg(n_echoes, esp, t2, t1=1.0, refocus_deg=180.0, excite_deg=90.0):
    """CPMG echo amplitudes |echo 1..n_echoes| by extended phase graphs: returns [..., n_echoes]; esp, t2, t1 in ONE time unit.
    esp = echo spacing; the default t1 = 1.0 means 1 s, so pass t1 in ms when esp and t2 are in ms (esp or the
    smallest t2 above t1 warns: T1 is never below T2 or the echo spacing). refocus_deg and
    excite_deg are the ACTUAL (B1-scaled) flip angles in degrees. t2, t1, refocus_deg, excite_deg may be arrays
    (broadcast; one echo train per element, [n_echoes] for scalars). Hennig 1988; Weigel 2015. Excitation about the
    axis perpendicular to the refocusing axis. With imperfect refocusing, stimulated echoes make the decay
    non-exponential (even echoes higher than odd ones): a mono-exponential fit then biases T2; use epg_t2_dictionary."""
    t2, t1, ar, ae = np.broadcast_arrays(
        np.asarray(t2, float),
        np.asarray(t1, float),
        np.deg2rad(np.asarray(refocus_deg, float)),
        np.deg2rad(np.asarray(excite_deg, float)),
    )
    sh = t2.shape
    t2, t1, ar, ae = (v.reshape(-1) for v in (t2, t1, ar, ae))
    if t2.size and (esp > t1.max() or t2.min() > t1.max()):
        warnings.warn(
            f"epg_cpmg: esp = {esp:g}, T2 from {t2.min():g} and t1 = {t1.max():g} are not in one unit (T1 is never below "
            "T2 or the echo spacing); pass t1 in the unit of esp and T2 (the default 1.0 means 1 s)"
        )
    n = 2 * n_echoes + 2
    out = np.empty((t2.size, n_echoes))
    blk = max(1, 500000 // n)
    for s in range(0, t2.size, blk):
        sl = slice(s, s + blk)
        v = len(t2[sl])
        F = np.zeros((3, v, n), complex)
        F[2, :, 0] = 1.0  # F+, F-, Z
        E1 = np.exp(-esp / 2 / t1[sl])[:, None]
        E2 = np.exp(-esp / 2 / t2[sl])[:, None]

        def mix(F, R):
            return np.stack(
                [
                    R[r][0][:, None] * F[0] + R[r][1][:, None] * F[1] + R[r][2][:, None] * F[2]
                    for r in range(3)
                ]
            )

        def half_interval(F):
            F[:2] *= E2
            F[2] *= E1
            F[2, :, 0] += 1 - E1[:, 0]
            F[0, :, 1:] = F[0, :, :-1].copy()
            F[1, :, :-1] = F[1, :, 1:].copy()
            F[1, :, -1] = 0
            F[0, :, 0] = np.conj(F[1, :, 0])
            return F

        F = mix(F, _rot(ae[sl], np.pi / 2))
        Rf = _rot(ar[sl], 0.0)
        for e in range(n_echoes):
            F = half_interval(mix(half_interval(F), Rf))
            out[sl, e] = np.abs(F[0, :, 0])
    return out.reshape(sh + (n_echoes,))


def epg_t2_dictionary(n_echoes, esp, t2_grid, b1_grid, t1=1.0, refocus_deg=180.0, excite_deg=90.0):
    """EPG dictionary over (T2, B1) for fit_dictionary, esp, t2_grid, t1 in ONE time unit: returns (dictionary [n_t2 * n_b1, n_echoes], params [n, 2]).
    params rows are (T2, B1). esp = echo spacing; the default t1 = 1.0 means 1 s; b1_grid = actual / nominal
    flip angle, scaling both excite_deg and refocus_deg (nominal angles in degrees). Build it with the sample's own
    T1 (pass it): below 180 deg refocusing, stimulated echoes decay with T1 and a default T1 biases T2 by several
    percent. Refocusing angles a and 360 - a give identical echo trains, so B1 above and below the value that makes
    the refocusing angle 180 deg cannot be distinguished: keep b1_grid on one side or use a measured B1 map.
    The grid is a product grid, T2 outer and B1 inner, as fit_dictionary(interpolate=True) needs."""
    T2, B = np.meshgrid(np.asarray(t2_grid, float), np.asarray(b1_grid, float), indexing="ij")
    T2 = T2.ravel()
    B = B.ravel()
    return epg_cpmg(n_echoes, esp, T2, t1, refocus_deg * B, excite_deg * B), np.stack([T2, B], 1)


# ---- arterial spin labelling (consensus single-compartment model, Alsop et al. 2015) ------------------------
def _reversed(where, delta_m):
    """Warn when the subtraction looks reversed (label - control): the median of the finite values is negative."""
    d = np.asarray(delta_m, float)
    d = d[np.isfinite(d)]
    if d.size and np.median(d) < 0:
        warnings.warn(
            f"{where}: the median of delta_m is negative; expected control - label (the order of control and label "
            "differs between vendors: swap the subtraction)"
        )


def asl_cbf_pcasl(delta_m, m0, pld, label_duration, t1_blood=1.65, efficiency=0.85, partition=0.9):
    """Single-delay PCASL CBF (ml/100 g/min), times in seconds; pass the tissue M0: lambda is applied here, do not divide M0 by lambda.
    6000 partition delta_m exp(pld / t1_blood) / (2 efficiency t1_blood m0 (1 - exp(-label_duration / t1_blood)))
    (Alsop et al. 2015). delta_m = control - label [...], in the scaling of m0 [...]; pld = post-labelling delay from
    the END of labelling to the readout, scalar or array broadcast over slices (slice_delays); label_duration and
    t1_blood (1.65 s = blood at 3 T) in seconds. m0 = equilibrium (proton-density) signal of the tissue voxel,
    corrected if its TR was short (m0_finite_tr); efficiency = labelling efficiency as a fraction, including
    background suppression (asl_effective_efficiency); partition = lambda (ml/g).
    Raises for pld or label_duration above 20 s or t1_blood above 10 s (milliseconds) and for an efficiency outside
    (0, 1] (percent); warns when the median delta_m is negative (label - control)."""
    _seconds("asl_cbf_pcasl", 20.0, pld=pld, label_duration=label_duration)
    _seconds("asl_cbf_pcasl", 10.0, t1_blood=t1_blood)
    _fraction("asl_cbf_pcasl", efficiency=efficiency)
    _reversed("asl_cbf_pcasl", delta_m)
    return (
        6000
        * partition
        * np.asarray(delta_m)
        * np.exp(pld / t1_blood)
        / (2 * efficiency * t1_blood * np.asarray(m0) * (1 - np.exp(-label_duration / t1_blood)))
    )


def asl_effective_efficiency(alpha, n_pulses=0, eta_pulse=1.0):
    """Labelling efficiency seen at readout with background suppression: alpha x eta_pulse^n_pulses (fractions, not percent).
    Consensus convention (Alsop et al. 2015): each of the n_pulses background-suppression inversions multiplies the
    label by its inversion efficiency eta_pulse, slightly below 1. Omitting it underestimates CBF by eta^n. Use the
    protocol's own definition of eta. alpha and eta_pulse must be in (0, 1]."""
    _fraction("asl_effective_efficiency", alpha=alpha, eta_pulse=eta_pulse)
    return float(alpha) * float(eta_pulse) ** int(n_pulses)


def slice_delays(pld_first_s, acquisition_order, spacing_s, n_slices=None):
    """Post-labelling delay (s) of every slice INDEX of a 2-D multislice readout: returns [n_slices], indexed by slice index.
    The slice acquired r-th (position r in acquisition_order, 0-based) has pld_first_s + r x spacing_s (time between
    slice excitations, s). acquisition_order lists the slice indices (0-based) in the order they were excited
    (interleaved orders included), not the rank of each slice. n_slices defaults to max index + 1."""
    order = [int(i) for i in acquisition_order]
    n = int(n_slices or (max(order) + 1))
    out = np.full(n, np.nan)
    for r, z in enumerate(order):
        out[z] = float(pld_first_s) + r * float(spacing_s)
    if np.isnan(out).any():
        raise ValueError("acquisition_order does not cover every slice index")
    return out


def asl_cbf_pasl(delta_m, m0, ti, ti1, t1_blood=1.65, efficiency=0.98, partition=0.9):
    """PASL (QUIPSS II / Q2TIPS) CBF (ml/100 g/min), times in seconds; pass the tissue M0: lambda is applied here, do not divide M0 by lambda.
    6000 partition delta_m exp(ti / t1_blood) / (2 efficiency ti1 m0) (Alsop et al. 2015). delta_m = control - label
    [...], in the scaling of m0 [...]; ti = inversion time (labelling to readout), ti1 = bolus duration, t1_blood in
    seconds; efficiency as a fraction; partition = lambda (ml/g). Raises for ti or ti1 above 20 s or t1_blood above
    10 s (milliseconds) and for an efficiency outside (0, 1] (percent); warns when the median delta_m is negative
    (label - control)."""
    _seconds("asl_cbf_pasl", 20.0, ti=ti, ti1=ti1)
    _seconds("asl_cbf_pasl", 10.0, t1_blood=t1_blood)
    _fraction("asl_cbf_pasl", efficiency=efficiency)
    _reversed("asl_cbf_pasl", delta_m)
    return (
        6000
        * partition
        * np.asarray(delta_m)
        * np.exp(ti / t1_blood)
        / (2 * efficiency * ti1 * np.asarray(m0))
    )


def m0_finite_tr(m0_measured, tr, t1_tissue=1.3):
    """Fully relaxed M0 from an M0 image with a finite (preparation) TR: m0_measured / (1 - exp(-tr / t1_tissue)); tr, t1_tissue in seconds.
    t1_tissue: scalar or map [...]; any ONE time unit works, the default 1.3 means seconds. Warns when tr is above
    20 t1_tissue (the correction is below 2e-9) or below t1_tissue / 20 (a correction above a factor 20): tr and
    t1_tissue are then probably in two units."""
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.asarray(tr, float) / np.asarray(t1_tissue, float)
    ratio = ratio[np.isfinite(ratio)]
    if ratio.size and (ratio.min() > 20 or ratio.max() < 0.05):
        warnings.warn(
            f"m0_finite_tr: tr / t1_tissue is {np.median(ratio):g}; tr and t1_tissue must be in one unit (the default "
            "t1_tissue = 1.3 means seconds)"
        )
    return np.asarray(m0_measured, float) / (1 - np.exp(-tr / t1_tissue))


def asl_pairs_by_delay(volumes, volume_types, delays):
    """Group an ASL series [..., n_vol] by delay: returns (unique delays, deltaM [..., n_delay] = mean(control) - mean(label)).
    volumes: volume axis LAST, any volume order; volume_types [n_vol]: 'control' or 'label' per volume (BIDS
    aslcontext); other words (m0scan, ...) are ignored; delays [n_vol]: PLD (pCASL) or TI (PASL) per volume, returned
    in the unit given. Raises when a delay has no 'control' or no 'label' volume."""
    v = np.asarray(volumes, float)
    ty = np.asarray([str(x).strip().lower() for x in volume_types])
    _last_axis("asl_pairs_by_delay", v, len(ty), "volume")
    d = np.round(np.asarray(delays, float), 6)
    u = np.unique(d[np.isin(ty, ["control", "label"])])
    lone = [
        float(x)
        for x in u
        if not (np.any((ty == "control") & (d == x)) and np.any((ty == "label") & (d == x)))
    ]
    if lone or not len(u):
        raise ValueError(
            f"asl_pairs_by_delay: no 'control' or no 'label' volume at delay {lone if lone else 'any'}; volume_types holds "
            f"{sorted(set(ty.tolist()))}: name the volumes 'control' and 'label'"
        )
    out = [
        v[..., (ty == "control") & (d == x)].mean(-1) - v[..., (ty == "label") & (d == x)].mean(-1)
        for x in u
    ]
    return u, np.stack(out, -1)


def _gkm(pld, att, tau, cbf, m0, t1_blood=1.65, efficiency=0.85, partition=0.9):
    pld = np.asarray(pld, float)
    att = np.asarray(att, float)
    t = tau + pld
    f = np.asarray(cbf, float) / 6000.0
    m0b = np.asarray(m0, float) / partition
    amp = 2 * efficiency * m0b * f * t1_blood * np.exp(-att / t1_blood)
    during = amp * (1 - np.exp(-np.clip(t - att, 0, None) / t1_blood))
    after = amp * np.exp(-np.clip(pld - att, 0, None) / t1_blood) * (1 - np.exp(-tau / t1_blood))
    return np.where(t < att, 0.0, np.where(t < att + tau, during, after))


def asl_gkm_pcasl(pld, att, tau, cbf=1.0, m0=1.0, t1_blood=1.65, efficiency=0.85, partition=0.9):
    """pCASL kinetic-model dM for cbf in ml/100 g/min, times in seconds; pass the tissue M0: lambda is applied here, do not divide M0 by lambda.
    Returns dM in the units of m0. Buxton 1998 general kinetic model, single compartment, tissue T1 = blood T1, no
    outflow. pld = time from the END of labelling to the readout of this voxel (add the slice timing offset for 2-D
    multi-slice); att = arrival time measured from the START of labelling; tau = label duration. The time since the
    start of labelling is therefore tau + pld (a frequent error is to use pld alone). t1_blood in seconds; efficiency
    as a fraction; partition = lambda (ml/g). Arrays broadcast. For pld >= att this reduces exactly to the
    single-delay formula (asl_cbf_pcasl). Raises for pld, att or tau above 20 s or t1_blood above 10 s
    (milliseconds) and for an efficiency outside (0, 1] (percent)."""
    _seconds("asl_gkm_pcasl", 20.0, pld=pld, att=att, tau=tau)
    _seconds("asl_gkm_pcasl", 10.0, t1_blood=t1_blood)
    _fraction("asl_gkm_pcasl", efficiency=efficiency)
    return _gkm(pld, att, tau, cbf, m0, t1_blood, efficiency, partition)


def fit_asl_multidelay(delta_m, m0, pld, tau, att_grid=None, **model):
    """Multi-delay pCASL [..., n_delay]: returns (cbf ml/100 g/min, att s), times in seconds; pass the tissue M0: lambda is applied here, do not divide M0 by lambda.
    Buxton model of asl_gkm_pcasl. delta_m = control - label averaged per delay (delay
    axis LAST, asl_pairs_by_delay); m0 [...] fully relaxed (m0_finite_tr); pld [n_delay] or [..., n_delay] (per-voxel
    effective delays: PLD + slice timing) from the END of labelling; tau = label duration; att is measured from the
    START of labelling. model: t1_blood, efficiency, partition of asl_gkm_pcasl. Grid search in ATT with closed-form
    CBF >= 0; att_grid (s) defaults to 0 .. last readout in 5 ms steps. A candidate is used only where the model has
    signal at two or more delays of the voxel (two unknowns need two samples).
    NaN is returned for (cbf, att) of a voxel that fits best at the last candidate with signal at two delays (its
    signal is at one delay only: two unknowns from one sample) and of a voxel with a non-finite input. A best ATT
    later than the voxel's longest delay is returned as fitted, with a counted warning: CBF there rests on the rising
    part of the curve; mask with att > max(pld) if the study excludes such voxels. att is NaN where
    cbf = 0. ATT shorter than the shortest effective delay is not identifiable: such voxels return the largest tied
    ATT, an upper bound. CBF >= 0 biases the mean of noisy voxels upward: for a region value fit the region-mean
    curve. Raises for pld, tau or att_grid above 20 s or t1_blood above 10 s (milliseconds), for an efficiency
    outside (0, 1] (percent) and for fewer than 2 delays; warns when the median delta_m is negative (label - control)."""
    Y = np.asarray(delta_m, float)
    sh = Y.shape[:-1]
    n = Y.shape[-1]
    Y = Y.reshape(-1, n)
    M0 = np.broadcast_to(np.asarray(m0, float), sh).reshape(-1)
    if np.ndim(pld) == 0 or np.shape(pld)[-1] != n or n < 2:
        raise ValueError(
            f"fit_asl_multidelay: delta_m has {n} values on its last axis and pld has shape {np.shape(pld)}; the delay axis "
            "must be the LAST axis, [..., n_delay], with two or more delays (one delay: asl_cbf_pcasl)"
        )
    _seconds(
        "fit_asl_multidelay",
        20.0,
        pld=pld,
        tau=tau,
        **({} if att_grid is None else {"att_grid": att_grid}),
    )
    _seconds("fit_asl_multidelay", 10.0, t1_blood=model.get("t1_blood", 1.65))
    _fraction("fit_asl_multidelay", efficiency=model.get("efficiency", 0.85))
    _reversed("fit_asl_multidelay", Y)
    P = np.broadcast_to(np.asarray(pld, float), sh + (n,)).reshape(-1, n)
    fin = np.isfinite(Y).all(1) & np.isfinite(M0) & np.isfinite(P).all(1)
    Ps = np.sort(P, 1)
    two = tau + Ps[:, -2]  # the model has signal at two or more delays for att < two
    grid = (
        np.arange(0.0, float(np.nanmax(P) + tau), 0.005)
        if att_grid is None
        else np.asarray(att_grid, float)
    )
    best = np.full(len(Y), np.inf)
    cbf = np.zeros(len(Y))
    att = np.full(len(Y), np.nan)
    last = np.full(len(Y), -np.inf)
    tol = 1e-10 * np.sum(Y * Y, 1)
    for a in grid:
        ok = a < two
        if not ok.any():
            continue
        B = _gkm(P, a, tau, 1.0, M0[:, None], **model)  # signal per unit CBF
        bb = np.sum(B * B, 1)
        c = np.where(bb > 0, np.sum(B * Y, 1) / np.maximum(bb, 1e-30), 0.0)
        c = np.maximum(c, 0)
        sse = np.sum((Y - c[:, None] * B) ** 2, 1)
        take = ok & (sse <= best + tol)  # ties resolve to the largest ATT
        best[take] = sse[take]
        cbf[take] = c[take]
        att[take] = a
        last[ok] = np.maximum(last[ok], a)
    # best at the edge of the usable candidates
    end = fin & (cbf > 0) & (att == last) & (grid.max() >= two)
    late = fin & (cbf > 0) & ~end & (att > Ps[:, -1] + 2.5e-3)
    said = []
    if late.any():
        said.append(
            f"arrival later than the longest delay in {int(late.sum())} of {len(Y)} voxels: CBF there rests on the rising part "
            "of the curve; mask with att > max(pld) if the study excludes them"
        )
    if end.any():
        said.append(
            f"{int(end.sum())} of {len(Y)} voxels fit best at the last arrival time with signal at two delays (signal at one "
            "delay only, two unknowns from one sample): CBF and ATT set to NaN"
        )
    if said:
        warnings.warn("fit_asl_multidelay: " + "; ".join(said))
    att[cbf == 0] = np.nan
    cbf[end | ~fin] = np.nan
    att[end | ~fin] = np.nan
    return cbf.reshape(sh), att.reshape(sh)


# ---- DCE-MRI (Tofts / extended Tofts) ---------------------------------------------------------------------
def spgr_concentration(signal, t10, tr, flip_deg, relaxivity, n_baseline, b1=1.0):
    """Contrast-agent concentration (mM) from spoiled-GRE DCE signal [..., n_t]: returns (C [..., n_t], M0 [...]); t10, tr in seconds.
    signal: time axis LAST; t10 = pre-contrast T1, scalar or map [...]; tr = repetition time; flip_deg = nominal flip
    angle in degrees; relaxivity r1 in 1/(mM s); n_baseline = number of frames before the bolus (first frames of the
    series); b1 = actual / nominal flip angle, scalar or map [...]. Fast exchange, R1 = R10 + r1 C: M0 per voxel from
    the mean of the first n_baseline frames and t10 (inverting S = M0 sin(a)(1 - E1)/(1 - cos(a) E1)); each frame is
    then inverted exactly to R1. Warns when tr >= 1 or the median t10 is above 20 (milliseconds: C is then in mM
    only for a relaxivity in 1/(mM ms)) and when tr exceeds the median t10 (two units). Raises when n_baseline < 1."""
    S = np.asarray(signal, float)
    t10f = np.asarray(t10, float)
    t10f = t10f[np.isfinite(t10f) & (t10f > 0)]
    med = float(np.median(t10f)) if t10f.size else np.nan
    if tr >= 1 or med > 20 or tr > med:
        warnings.warn(
            f"spgr_concentration: tr = {tr:g} and median t10 = {med:g} are expected in seconds, both (spoiled-GRE DCE has "
            "tr of a few thousandths of a second and t10 near 1 s); with milliseconds C is in mM only for a relaxivity in "
            "1/(mM ms)"
        )
    if n_baseline < 1:
        raise ValueError(
            "spgr_concentration: n_baseline must be 1 or more (frames before the bolus, used for M0)"
        )
    r10 = 1.0 / np.maximum(np.asarray(t10, float), 1e-6)
    a = np.deg2rad(flip_deg) * np.asarray(b1, float) * np.ones_like(r10)
    e10 = np.exp(-tr * r10)
    f0 = np.sin(a) * (1 - e10) / (1 - np.cos(a) * e10)
    m0 = S[..., :n_baseline].mean(-1) / np.maximum(f0, 1e-12)
    y = np.clip(S / np.maximum(m0 * np.sin(a), 1e-12)[..., None], 1e-9, 1 - 1e-9)
    e1 = np.clip((1 - y) / (1 - y * np.cos(a)[..., None]), 1e-12, 1 - 1e-12)
    return (-np.log(e1) / tr - r10[..., None]) / relaxivity, m0


def conv_exp_pwlinear(t, x, k):
    """Exact integral of x(u) exp(-k (t_n - u)) du from t[0] to every sample t_n, x linear between samples: returns [n_t].
    t [n_t] increasing sample times (may be non-uniform); x [n_t]; k = rate in 1 / unit of t (scalar). This is the
    Tofts convolution with the AIF interpolated linearly between frames; a rectangular sum (np.convolve * dt) lags by
    about half a frame and biases vp and Ktrans. Checked against fine-grid quadrature in test_qmri_fit.py."""
    t = np.asarray(t, float)
    x = np.asarray(x, float)
    h = np.diff(t)
    kh = k * h
    small = np.abs(kh) < 1e-4
    with np.errstate(divide="ignore", invalid="ignore"):
        A = np.where(small, h * (1 - kh / 2 + kh**2 / 6), -np.expm1(-kh) / np.where(small, 1, k))
        B = np.where(small, h * (0.5 - kh / 6 + kh**2 / 24), (h - A) / np.where(small, 1, kh))
    E = np.exp(-kh)
    out = np.zeros_like(x)
    for n in range(len(h)):
        out[n + 1] = E[n] * out[n] + x[n] * A[n] + (x[n + 1] - x[n]) * B[n]
    return out


def tofts_concentration(t, cp, ktrans, ve, vp=0.0):
    """Extended Tofts tissue concentration [n_t] for PLASMA cp [n_t]; ktrans per unit of t (1/s for t in seconds, x60 for 1/min).
    Ct(t) = vp Cp(t) + ktrans int Cp(u) exp(-kep (t - u)) du, kep = ktrans / ve, with Cp linear between the samples
    t (may be non-uniform; t[0] is the start of the integral). cp is the PLASMA concentration,
    Cp = Cblood / (1 - Hct). ve, vp = volume fractions."""
    return vp * np.asarray(cp, float) + ktrans * conv_exp_pwlinear(t, cp, ktrans / ve)


def _tofts_solve(Y, q, cpt, extended):
    """Closed-form (Ktrans, vp) [n_voxel, 2] at one kep, with vp >= 0 and Ktrans not clipped, and the design matrix
    [n_t, 2]; q = convolution at the frames."""
    M = np.stack([q, cpt], 1)
    if extended:
        G = M.T @ M
        sol = np.linalg.solve(G + 1e-12 * np.trace(G) * np.eye(2), (Y @ M).T).T
        neg = sol[:, 1] < 0  # vp >= 0: refit Ktrans alone
        sol[neg, 1] = 0
        sol[neg, 0] = (Y[neg] @ q) / max(q @ q, 1e-30)
    else:
        sol = np.stack([(Y @ q) / max(q @ q, 1e-30), np.zeros(len(Y))], 1)
    return sol, M


def _tofts_sse(Y, cpt, conv, extended, grid):
    """Squared error [n_voxel, n_grid] of the closed-form (Ktrans, vp) fit at every kep of grid; conv(kep) = convolution at the frames."""
    sse = np.empty((len(Y), len(grid)))
    for j, kep in enumerate(grid):
        sol, M = _tofts_solve(Y, conv(kep), cpt, extended)
        sse[:, j] = np.sum((Y - sol @ M.T) ** 2, 1)
    return sse


def _tofts_refine(Y, cpt, conv, extended, grid, sse):
    """Parabola in log kep around the best grid point, then the closed-form (Ktrans, vp) at the refined kep."""
    j = np.clip(np.argmin(sse, 1), 1, len(grid) - 2)
    lg = np.log(grid)
    rows = np.arange(len(Y))
    y0, y1, y2 = sse[rows, j - 1], sse[rows, j], sse[rows, j + 1]
    den = y0 - 2 * y1 + y2
    step = np.where(den > 0, 0.5 * (y0 - y2) / np.where(den > 0, den, 1), 0)
    lk = lg[j] + np.clip(step, -1, 1) * (lg[1] - lg[0])
    kep = np.exp(lk)
    ktrans = np.empty(len(Y))
    vp = np.empty(len(Y))
    err = np.empty(len(Y))
    rounded = np.round(lk, 9)
    for u in np.unique(rounded):  # group voxels sharing the refined kep
        idx = np.flatnonzero(rounded == u)
        Ysub = Y[idx]
        sol, M = _tofts_solve(Ysub, conv(np.exp(u)), cpt, extended)
        sol[:, 0] = np.maximum(sol[:, 0], 0)
        ktrans[idx], vp[idx] = sol[:, 0], sol[:, 1]
        err[idx] = np.sqrt(np.mean((Ysub - sol @ M.T) ** 2, 1))
    return dict(ktrans=ktrans, ve=np.where(kep > 0, ktrans / kep, np.nan), vp=vp, kep=kep, rmse=err)


def fit_tofts(
    t,
    ct,
    cp,
    extended=True,
    kep_range=None,
    n_grid=400,
    time_unit=None,
    t_aif=None,
    hematocrit=None,
    delay_grid=None,
):
    """(Extended) Tofts fit of ct [..., n_t] with PLASMA cp: returns dict ktrans, kep (per unit of t), ve, vp, rmse [...].
    t [n_t] frame times in any unit (may be non-uniform; t[0] is the start of the integral); ct = tissue
    concentration, time axis LAST; cp [n_t] = PLASMA concentration at t, Cp = Cblood / (1 - Hct); extended=False
    fits vp = 0. Ktrans and kep are per unit of t (1/s for t in seconds): pass time_unit='s' or 'min' (the unit of t)
    and the dict also holds ktrans_per_min and kep_per_min (raises when t spans less than 20 with 's' or more than
    120 with 'min': a DCE series lasts between 20 s and 120 min). kep_range = (lowest, highest) of the n_grid-point
    log grid in 1 / unit of t, default (1e-3 / (t[-1] - t[0]), 5 / median frame spacing).
    t_aif [n_aif]: times of cp when it is known on its own (finer) grid, on the clock of t and covering t; the
    convolution then runs on that grid (frames of 5 to 15 s undersample a first pass of about 10 s). hematocrit: cp
    is a BLOOD curve and is divided by (1 - hematocrit) here (a fraction in [0, 1)). delay_grid: candidate delays in the unit
    of t; a positive delay means the bolus reaches the tissue that much later than the measured cp, Cp(t - delay),
    with cp held at its first or last value outside its samples; the best one per voxel is returned as 'delay'
    (it needs cp on a grid finer than the delay: pass t_aif).
    Method: for each kep on the grid the model is linear in (Ktrans, vp), solved in closed form for all voxels
    (Ktrans >= 0, vp >= 0); the best kep is refined by a parabola in log kep. The convolution is exact for Cp linear
    between samples (conv_exp_pwlinear). ve above 1 (no washout within the scan) is returned as fitted.
    Test it on curves simulated by an independent route (fine-grid quadrature), not with this function."""
    t = np.asarray(t, float)
    cp = np.asarray(cp, float)
    Y = np.asarray(ct, float)
    sh = Y.shape[:-1]
    _last_axis("fit_tofts", Y, len(t), "t")
    if time_unit not in (None, "s", "min"):
        raise ValueError("fit_tofts: time_unit must be 's' or 'min' (the unit of t)")
    span = t[-1] - t[0]
    if (time_unit == "s" and span < 20) or (time_unit == "min" and span > 120):
        raise ValueError(
            f"fit_tofts: t spans {span:g} with time_unit='{time_unit}'; a DCE series lasts between 20 s and 120 min, so t is "
            "in the other unit"
        )
    if hematocrit is not None:
        if not 0 <= hematocrit < 1:
            raise ValueError(f"fit_tofts: hematocrit = {hematocrit:g} must be a fraction in [0, 1)")
        cp = cp / (1.0 - hematocrit)
    if len(cp) != (len(t) if t_aif is None else len(t_aif)):
        raise ValueError(
            f"fit_tofts: cp has {len(cp)} samples; expected one per frame time ({len(t)}) or one per t_aif time (pass t_aif)"
        )
    Y = Y.reshape(-1, len(t))
    if kep_range is None:
        kep_range = (1e-3 / (t[-1] - t[0]), 5.0 / max(np.median(np.diff(t)), 1e-9))
    grid = np.geomspace(*kep_range, n_grid)
    if t_aif is None and delay_grid is None:  # the input function on the frame times, no delay

        def conv(kep):
            return conv_exp_pwlinear(t, cp, kep)

        out = _tofts_refine(Y, cp, conv, extended, grid, _tofts_sse(Y, cp, conv, extended, grid))
    else:
        ta = t if t_aif is None else np.asarray(t_aif, float)
        if np.any(np.diff(ta) <= 0) or np.any(np.diff(t) <= 0) or ta[0] > t[0] or ta[-1] < t[-1]:
            raise ValueError(
                "fit_tofts: t and t_aif must increase, on one clock, and t_aif must cover t (t_aif[0] <= t[0], t_aif[-1] >= t[-1])"
            )

        def on_frames(delay):  # delayed AIF on the union grid of its samples and the frames
            g = np.unique(np.concatenate([ta, ta + delay, t]))
            g = g[(g >= ta[0]) & (g <= t[-1])]
            x = np.interp(g - delay, ta, cp)
            idx = np.searchsorted(g, t)
            return x[idx], (lambda kep: conv_exp_pwlinear(g, x, kep)[idx])

        delays = np.atleast_1d(np.asarray([0.0] if delay_grid is None else delay_grid, float))
        low = np.full(len(Y), np.inf)
        pick = np.zeros(len(Y), int)
        keep = np.full((len(Y), n_grid), np.nan)
        for k, dly in enumerate(delays):  # delay by the grid-search error, then one refinement
            sse = _tofts_sse(Y, *on_frames(dly), extended, grid)
            mn = sse.min(1)
            upd = mn < low
            low[upd] = mn[upd]
            pick[upd] = k
            keep[upd] = sse[upd]
        out = {key: np.full(len(Y), np.nan) for key in ("ktrans", "ve", "vp", "kep", "rmse")}
        for k in np.unique(pick):
            sel = pick == k
            cpt, conv = on_frames(delays[k])
            res = _tofts_refine(Y[sel], cpt, conv, extended, grid, keep[sel])
            for key in out:
                out[key][sel] = res[key]
        if delay_grid is not None:
            out["delay"] = delays[pick]
    if time_unit is not None:
        per_min = 60.0 if time_unit == "s" else 1.0
        out["ktrans_per_min"] = out["ktrans"] * per_min
        out["kep_per_min"] = out["kep"] * per_min
    return {k: v.reshape(sh) for k, v in out.items()}


def fit_tofts_linear(t, ct, cp, extended=True):
    """Linear (extended) Tofts fit (Murase 2004), an initial estimate only: returns (Ktrans per unit of t, ve, vp) arrays [...].
    t [n_t] frame times; ct [..., n_t] tissue concentration (time axis LAST); cp [n_t] PLASMA concentration at t.
    Ct = (Ktrans + kep vp) int Cp - kep int Ct + vp Cp with integrals by the trapezoid rule, so it is biased when
    frames are coarse; extended=False drops vp. Prefer fit_tofts."""
    t = np.asarray(t, float)
    cp = np.asarray(cp, float)
    Y = np.asarray(ct, float)
    sh = Y.shape[:-1]
    _last_axis("fit_tofts_linear", Y, len(t), "t")
    Y = Y.reshape(-1, len(t))
    icp = np.concatenate([[0], np.cumsum((cp[1:] + cp[:-1]) / 2 * np.diff(t))])
    ict = np.concatenate(
        [np.zeros((len(Y), 1)), np.cumsum((Y[:, 1:] + Y[:, :-1]) / 2 * np.diff(t), 1)], 1
    )
    out = []
    for y, ic in zip(Y, ict):
        A = np.stack([icp, -ic] + ([cp] if extended else []), 1)
        c, *_ = np.linalg.lstsq(A, y, rcond=None)
        kep = c[1]
        vp = c[2] if extended else 0.0
        ktrans = c[0] - kep * vp
        out.append((ktrans, ktrans / kep if kep != 0 else np.nan, vp))
    o = np.array(out).T
    return tuple(v.reshape(sh) for v in o)
