"""Diffusion gradient-table frames, tensor fit and tensor scalars (numpy only; tested in test_gradient_frames.py).

Conventions: gradient vectors are (n, 3), one row per volume (the 3 x n rows of a .bvec file are accepted and
transposed); signals are (..., n) with the volume axis LAST; b in s/mm^2 gives D in mm^2/s. Frames:
- world (scanner/RAS+ in NIfTI terms): the frame of the image affine's output coordinates.
- array: components along the image array axes i, j, k (what a voxelwise numpy fit "sees").
- FSL bvecs: array-axis components, with the x (i) component negated when the determinant of the
  affine's 3x3 part is positive (FSL's radiological voxel convention; documented by FSL and MRtrix3).
MRtrix3 gradient tables (-grad) are in world coordinates. Vendor vector files may use patient LPS components
(world_from_lps) and encode b in the vector norm (bvals_bvecs_from_vectors). Check what each tool expects, convert
explicitly, and verify with a forward phantom built from world-frame gradients (simulate_tensor_signal).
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


def _as_n3(v, name="vectors"):
    """Float copy of vectors whose last axis has length 3; a 2-D 3 x n array (n != 3, the rows of a .bvec file) is
    transposed to (n, 3); any other shape raises."""
    v = np.array(v, float)
    if v.ndim == 2 and v.shape[0] == 3 and v.shape[1] != 3:
        return v.T.copy()
    if v.ndim == 0 or v.shape[-1] != 3:
        raise ValueError(
            f"{name}: expected shape (n, 3), one row per volume, or the 3 x n rows of a .bvec file; got {v.shape}"
        )
    return v


def _warn_non_unit(g, weighted, who):
    """One warning when a diffusion-weighted volume has a gradient vector whose norm is off 1 by more than 1 %."""
    n = np.linalg.norm(g[weighted], axis=-1)
    off = np.abs(n - 1) > 0.01
    if off.any():
        warnings.warn(
            f"{who}: {int(off.sum())} of {off.size} diffusion-weighted volumes have a gradient vector with norm outside "
            f"0.99 to 1.01 (range {n.min():.3g} to {n.max():.3g}); g must be unit vectors. If the norm encodes the "
            f"b-value, convert with bvals_bvecs_from_vectors first.",
            stacklevel=3,
        )


def direction_cosines(affine):
    """3x3 matrix whose columns are the unit world directions of the array axes i, j, k.
    affine: NIfTI affine (4, 4) or its (3, 3) part, array index -> world mm."""
    A = np.asarray(affine, float)[:3, :3]
    return A / np.linalg.norm(A, axis=0, keepdims=True)


def _flip_x(affine):
    return np.linalg.det(np.asarray(affine, float)[:3, :3]) > 0


def array_from_world(g_world, affine):
    """World-frame vectors -> array-axis components; returns an array of the shape of g_world.
    g_world: (n, 3) or (..., 3) world (RAS+) components; affine: NIfTI affine of the image."""
    return _as_n3(g_world, "g_world") @ direction_cosines(affine)


def world_from_array(v_array, affine):
    """Array-axis components -> world (RAS+) components; returns an array of the shape of v_array.
    v_array: (n, 3) or (..., 3), e.g. the principal eigenvector map of a fit made with array-frame gradients;
    affine: NIfTI affine of the image."""
    return _as_n3(v_array, "v_array") @ direction_cosines(affine).T


def fsl_from_world(g_world, affine):
    """World-frame gradient directions -> FSL bvecs (n, 3): array-axis components, x negated when det(affine) > 0.
    g_world: (n, 3) world (RAS+) components, e.g. an MRtrix3 -grad table; affine: NIfTI affine of the image.
    Write the result as three rows (result.T) for a .bvec file."""
    v = array_from_world(g_world, affine)
    if _flip_x(affine):
        v[..., 0] *= -1
    return v


def array_from_fsl(bvecs, affine):
    """FSL bvecs -> array-axis components (n, 3): x negated when det(affine[:3, :3]) > 0.
    bvecs: (n, 3), or the 3 x n rows of a .bvec file as np.loadtxt returns them (n != 3; read_fsl_bvecs handles
    every n); affine: NIfTI affine of the image the bvecs belong to."""
    v = np.array(bvecs, float)
    if v.ndim == 1 and v.size % 3 == 0:
        v = v.reshape(-1, 3)
    v = _as_n3(v, "bvecs").reshape(-1, 3)
    if _flip_x(affine):
        v[:, 0] *= -1
    return v


def world_from_fsl(bvecs, affine):
    """FSL bvecs -> world (RAS+) components (n, 3), the frame of MRtrix3 -grad tables.
    bvecs: (n, 3) or the 3 x n rows of a .bvec file (n != 3); affine: NIfTI affine of the image."""
    return world_from_array(array_from_fsl(bvecs, affine), affine)


def read_fsl_bvecs(path):
    """Read an FSL .bvec text file as (n, 3) FSL bvecs.
    path: file with three rows (x, y, z components: the FSL layout, assumed also for exactly three volumes) or with
    n rows of three numbers. Convert the result with array_from_fsl or world_from_fsl."""
    v = np.loadtxt(path, ndmin=2)
    if v.shape[0] == 3:
        return v.T
    if v.shape[1] == 3:
        return v
    raise ValueError(
        f"{path}: expected three rows (FSL layout) or n rows of three numbers; got an array of shape {v.shape}"
    )


def world_from_lps(v_lps):
    """Patient LPS components (DICOM: +x left, +y posterior, +z superior) -> NIfTI world RAS+; same shape as v_lps.
    v_lps: (n, 3), (3,) or (..., 3); a 2-D 3 x n array (n != 3) is transposed to (n, 3)."""
    v = _as_n3(v_lps, "v_lps")
    v[..., :2] *= -1
    return v


def bvals_bvecs_from_vectors(vectors, b_max, zero_tol=1e-6):
    """Vendor vector lists whose NORM encodes the b-value: returns (bvals (n,), unit vectors (n, 3)).
    vectors: (n, 3) (or 3 x n) as stored, e.g. free-mode vector files with normalisation 'none'; b = b_max * |v|^2,
    with b_max the b-value of a vector of norm 1, in the unit you want bvals in (s/mm^2). Vectors with norm below
    zero_tol stay zero (b = 0). The frame is unchanged: convert it separately (world_from_lps, array_from_world).
    Check the scanner's documentation for whether b scales with |v|^2 (gradient amplitude squared)."""
    v = _as_n3(vectors, "vectors")
    n = np.linalg.norm(v, axis=-1)
    b = b_max * n**2
    u = np.where(n[..., None] > zero_tol, v / np.maximum(n[..., None], zero_tol), 0.0)
    return b, u


def simulate_tensor_signal(D_world, g_world, bvals, s0=1.0):
    """Forward phantom S = s0 exp(-b g^T D g) for one tensor; returns noise-free signals (n,).
    D_world: (3, 3) tensor in mm^2/s and g_world: (n, 3) UNIT vectors, both in WORLD coordinates (independent of any
    tool's internal frame; rows of b = 0 volumes may be zero); bvals: (n,) in s/mm^2; s0: signal at b = 0.
    Vectors of weighted volumes with a norm off 1 by more than 1 % give a warning."""
    g = _as_n3(g_world, "g_world")
    b = np.asarray(bvals, float)
    if g.ndim == 2 and b.shape == g.shape[:1]:
        _warn_non_unit(g, b > 0, "simulate_tensor_signal")
    return s0 * np.exp(-b * np.einsum("ni,ij,nj->n", g, np.asarray(D_world, float), g))


def _tensor_design(g):
    gx, gy, gz = g.T
    return np.stack([gx * gx, gy * gy, gz * gz, 2 * gx * gy, 2 * gx * gz, 2 * gy * gz], 1)


def fit_tensor_lls(signals, bvals, g, b0_threshold=50.0, weighted=False):
    """Log-linear diffusion tensor fit per voxel; returns (D (..., 3, 3), eigenvalues (..., 3) in descending order,
    principal eigenvector (..., 3)).
    signals: magnitudes (..., n), volume axis LAST. bvals: (n,); s/mm^2 gives D in mm^2/s. g: (n, 3) UNIT vectors in
    the frame you want D in (array_from_fsl for FSL bvecs; rows of b = 0 volumes are not used); a norm off 1 by more
    than 1 % in a weighted volume gives a warning (b encoded in the norm: bvals_bvecs_from_vectors).
    b0_threshold (unit of bvals): volumes with b <= b0_threshold are averaged to S0 and the others are fitted as
    -ln(S / S0) / b = g^T D g. Without such a volume, ln S0 is a seventh unknown of the fit of ln S.
    weighted=True: fit ln S of all volumes with a free S0 and weights S_fit^2 from two reweighting passes (Salvador
    et al., Hum Brain Mapp 2005;24:144; Veraart et al., NeuroImage 2013;81:335). Use it when a shell lies well below
    the highest b: dividing by b gives a low shell the largest noise weight (1 b = 0, 30 directions at b 200 and 30
    at b 1000, SNR 30: SD of MD 13 % by default, 2.6 % weighted; MD bias within 0.2 % for both).
    Raises ValueError with the cause when no b exceeds b0_threshold or when the weighted directions do not
    determine the tensor (design rank below 6, or below 7 with a free S0, e.g. one shell without a b = 0 volume).
    Voxels with a non-positive sample return NaN, with one warning that gives their number.
    FA, MD, AD, RD: tensor_scalars(eigenvalues)."""
    S = np.asarray(signals, float)
    b = np.asarray(bvals, float)
    g = _as_n3(g, "g")
    if b.ndim != 1 or S.shape[-1] != b.size or g.shape != (b.size, 3):
        raise ValueError(
            f"fit_tensor_lls: signals must be (..., n) with the volume axis LAST, bvals (n,) and g (n, 3); "
            f"got signals {S.shape}, bvals {b.shape}, g {g.shape}"
        )
    keep = b > b0_threshold
    if not keep.any():
        raise ValueError(
            f"fit_tensor_lls: no b-value exceeds b0_threshold={b0_threshold:g} (largest b: {b.max():g}). "
            f"b0_threshold is in the unit of bvals; its default assumes s/mm^2."
        )
    _warn_non_unit(g, keep, "fit_tensor_lls")
    shape = S.shape[:-1]
    free_s0 = weighted or not (~keep).any()
    if not free_s0:
        X = _tensor_design(g[keep])
        rank = int(np.linalg.matrix_rank(X))
        if rank < 6:
            raise ValueError(
                f"fit_tensor_lls: the {int(keep.sum())} volumes with b > b0_threshold={b0_threshold:g} give a design "
                f"matrix of rank {rank}; a tensor needs six non-collinear directions (check a b cutoff or a "
                f"volume selection). For a mean diffusivity from fewer directions use spectrum_fit.adc_fit."
            )
        with np.errstate(divide="ignore", invalid="ignore"):
            s0 = S[..., b <= b0_threshold].mean(-1, keepdims=True)
            y = -np.log(np.clip(S / s0, 1e-12, None)) / np.where(b > b0_threshold, b, np.inf)
        bad = ~((S[..., keep] > 0) & np.isfinite(S[..., keep])).all(-1) | ~(
            (s0[..., 0] > 0) & np.isfinite(s0[..., 0])
        )
        y = np.where(bad[..., None], 0.0, y)
        coef = np.linalg.lstsq(X, y[..., keep].reshape(-1, keep.sum()).T, rcond=None)[0].T
    else:
        bs = b / b.max()
        X = np.concatenate(
            [np.ones((b.size, 1)), -bs[:, None] * _tensor_design(np.where(b[:, None] > 0, g, 0.0))],
            1,
        )
        rank = int(np.linalg.matrix_rank(X))
        if rank < 7:
            raise ValueError(
                f"fit_tensor_lls: fitting S0 with the tensor needs a design matrix of rank 7, got {rank} from "
                f"{b.size} volumes: six non-collinear directions and two distinct b-values are required "
                f"(a b <= b0_threshold volume or a second shell)."
            )
        bad = ~((S > 0) & np.isfinite(S)).all(-1)
        y = np.log(np.where(bad[..., None], 1.0, S)).reshape(-1, b.size)
        beta = np.linalg.lstsq(X, y.T, rcond=None)[0].T
        if weighted:
            XX = (X[:, :, None] * X[:, None, :]).reshape(b.size, 49)
            for i0 in range(0, len(y), 65536):
                yc = y[i0 : i0 + 65536]
                bc = beta[i0 : i0 + 65536]
                for _ in range(2):
                    lw = 2 * (bc @ X.T)
                    w = np.exp(np.maximum(lw - lw.max(1, keepdims=True), -27.0))
                    bc = np.linalg.solve((w @ XX).reshape(-1, 7, 7), ((w * yc) @ X)[..., None])[
                        ..., 0
                    ]
                beta[i0 : i0 + 65536] = bc
        coef = beta[:, 1:] / b.max()
    dxx, dyy, dzz, dxy, dxz, dyz = coef.T
    D = np.stack(
        [
            np.stack([dxx, dxy, dxz], -1),
            np.stack([dxy, dyy, dyz], -1),
            np.stack([dxz, dyz, dzz], -1),
        ],
        -2,
    )
    w, V = np.linalg.eigh(D)
    order = np.argsort(w, axis=-1)[..., ::-1]
    w = np.take_along_axis(w, order, -1)
    V = np.take_along_axis(V, order[..., None, :], -1)
    D, w, v1 = (
        D.reshape(shape + (3, 3)),
        w.reshape(shape + (3,)),
        V[..., :, 0].reshape(shape + (3,)),
    )
    if bad.any():
        D[bad] = np.nan
        w[bad] = np.nan
        v1[bad] = np.nan
        warnings.warn(
            f"fit_tensor_lls: {int(bad.sum())} of {bad.size} voxels have a non-positive sample (or b = 0 mean) and "
            f"return NaN; mask them, and do not pass floor-corrected signals to a log fit.",
            stacklevel=2,
        )
    return D, w, v1


def tensor_scalars(eigenvalues, units="mm2/s"):
    """FA, MD, AD, RD from tensor eigenvalues (..., 3); returns (FA, MD, AD, RD), each of shape (...).
    eigenvalues: in mm^2/s (fit_tensor_lls with b in s/mm^2), in any order. MD = mean, AD = largest, RD = mean of the
    other two, FA = sqrt(3/2) |lambda - MD| / |lambda| (0 where all eigenvalues are 0); Basser and Pierpaoli, J Magn
    Reson B 1996;111:209. units: 'mm2/s' returns MD, AD, RD as given; 'um2/ms' multiplies them by 1000.
    Check value (arbitrary units): eigenvalues (3, 2, 1) give FA 0.4629, MD 2, AD 3, RD 1.5."""
    if units not in ("mm2/s", "um2/ms"):
        raise ValueError(f"tensor_scalars: units must be 'mm2/s' or 'um2/ms', got {units!r}")
    ev = np.asarray(eigenvalues, float)
    if ev.ndim == 0 or ev.shape[-1] != 3:
        raise ValueError(f"tensor_scalars: eigenvalues must be (..., 3), got {ev.shape}")
    md = ev.mean(-1)
    ad = ev.max(-1)
    rd = (ev.sum(-1) - ad) / 2
    num = np.sqrt(1.5 * ((ev - md[..., None]) ** 2).sum(-1))
    den = np.sqrt((ev**2).sum(-1))
    with np.errstate(divide="ignore", invalid="ignore"):
        fa = np.where(
            den > 0, num / np.where(den > 0, den, 1.0), np.where(np.isnan(den), np.nan, 0.0)
        )
    k = 1000.0 if units == "um2/ms" else 1.0
    return fa[()], md * k, ad * k, rd * k
