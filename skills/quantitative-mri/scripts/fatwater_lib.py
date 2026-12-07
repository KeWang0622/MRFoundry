"""MRFoundry water-fat separation: multi-peak fat, common R2*, regularized field map (numpy only; test:
python test_fatwater_lib.py).

Conventions: echo axis FIRST, complex signal [n_echo, ...] (qmri_fit and qsm_lib keep the contrast axis last:
np.moveaxis(x, -1, 0)); te_s, tr_s and T1 in seconds; offsets and field in Hz; b0_t in tesla; R2* in 1/s; PDFF in
percent. Signal per voxel (ONE phase-preserving coil combination, the same weights for every echo):
y(TE) = (W + F sum_p a_p exp(i s 2 pi f_p TE)) exp(-R2* TE) exp(i s 2 pi psi TE), f_p = (ppm_p - ppm_water) x
imaging frequency in MHz (the main fat peaks are NEGATIVE), psi the field map, s = sign = +1 when the phase of a
component at offset f grows as +2 pi f TE (sign=-1 for the opposite convention; unknown: fit both, keep the lower
median 'residual').
Default spectrum, liver triglyceride (Hamilton et al., NMR Biomed 2011;24:784-790; six-peak form of the ISMRM
fat-water toolbox): FAT_PPM_REL_WATER = (-3.80, -3.40, -2.60, -1.94, -0.39, 0.60) ppm from water, FAT_AMPLITUDES =
(0.087, 0.693, 0.128, 0.004, 0.039, 0.048). Use the spectrum supplied with the data when there is one.
Pure fat at field psi resembles pure water at psi + f_main (the water-fat swap), so fit_fat_water picks, per voxel,
among the local minima of the residual over the field the one that agrees with a smooth field estimated from
confident voxels. It needs no initial guess and works for isolated vials as long as the field is spatially smooth.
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

FAT_PPM_REL_WATER = (-3.80, -3.40, -2.60, -1.94, -0.39, 0.60)
FAT_AMPLITUDES = (0.087, 0.693, 0.128, 0.004, 0.039, 0.048)
GAMMA_BAR_MHZ = 42.577478518  # proton gyromagnetic ratio / 2 pi, MHz/T (CODATA 2018)


def fat_offsets_hz(
    b0_t=None,
    peaks_ppm=FAT_PPM_REL_WATER,
    reference_ppm=None,
    gamma_bar_mhz=GAMMA_BAR_MHZ,
    imaging_frequency_mhz=None,
    b0_T=None,
):
    """Offsets of the fat peaks from water in Hz (array, one per peak; the main peaks are negative) at b0_t tesla.
    Give exactly one of b0_t (b0_T is an alias; times gamma_bar_mhz in MHz/T) and imaging_frequency_mhz, the
    frequency the scanner stores (a nominal 3 T magnet can run a few percent below 3.0 T; the imaging frequency
    gives the true field). peaks_ppm: shifts relative to water (default FAT_PPM_REL_WATER, Hamilton et al., NMR
    Biomed 2011;24:784-790) with reference_ppm=None, or absolute chemical shifts with reference_ppm = the water
    shift (about 4.7). ValueError for a field outside 0 to 25 T (a frequency typed as tesla). Warns when every
    peak is positive and reference_ppm is None (absolute shifts taken as relative ones give offsets of the wrong
    sign and size)."""
    if sum(v is not None for v in (b0_t, b0_T, imaging_frequency_mhz)) != 1:
        raise ValueError(
            "fat_offsets_hz: give exactly one of b0_t (tesla; alias b0_T) and imaging_frequency_mhz"
        )
    ppm = np.asarray(peaks_ppm, float) - (0.0 if reference_ppm is None else float(reference_ppm))
    if reference_ppm is None and ppm.size and np.all(ppm > 0):
        warnings.warn(
            "fat_offsets_hz: every peak is positive and reference_ppm is None; peaks_ppm must be relative "
            "to water (main fat peak -3.4 ppm): pass reference_ppm=4.7 for absolute chemical shifts",
            stacklevel=2,
        )
    if imaging_frequency_mhz is not None:
        if not 0 < imaging_frequency_mhz / gamma_bar_mhz <= 25:
            raise ValueError(
                f"fat_offsets_hz: imaging_frequency_mhz = {imaging_frequency_mhz:g} must be in MHz "
                f"(0 to {25 * gamma_bar_mhz:.0f} MHz, the range of 0 to 25 tesla)"
            )
        return ppm * float(imaging_frequency_mhz)
    b0 = b0_t if b0_t is not None else b0_T
    if not np.all((np.asarray(b0, float) > 0) & (np.asarray(b0, float) <= 25)):
        raise ValueError(
            f"fat_offsets_hz: b0_t = {np.max(b0):g} must be in tesla (0 to 25 T); for the imaging "
            f"frequency in MHz pass imaging_frequency_mhz"
        )
    return ppm * 1e-6 * gamma_bar_mhz * 1e6 * b0


def fat_basis(te_s, offsets_hz, amplitudes=FAT_AMPLITUDES, sign=1):
    """Complex fat signal per unit fat at each echo time, array [n_echo]: sum_p a_p exp(i sign 2 pi f_p TE).
    te_s in seconds; offsets_hz from fat_offsets_hz; amplitudes a_p of the same peaks (normalized to sum 1 here;
    default FAT_AMPLITUDES, for the default peaks only); sign as in the module docstring."""
    a = np.asarray(amplitudes, float)
    f = np.asarray(offsets_hz, float)
    te = np.asarray(te_s, float)
    if a.shape != f.shape and f.size != 1:
        raise ValueError(
            f"fat_basis: {f.size} offsets but {a.size} amplitudes: pass the amplitudes of the same peaks"
        )
    a = a / a.sum()
    return np.sum(a[:, None] * np.exp(1j * sign * 2 * np.pi * f[:, None] * te[None, :]), 0)


def _smooth(values, weights, mask, sigma_vox):
    """Normalized Gaussian smoothing inside the mask (FFT, zero padded); returns the smooth map everywhere."""
    sh = values.shape
    pad = [int(3 * sigma_vox) + 1] * len(sh)
    shp = tuple(s + 2 * p for s, p in zip(sh, pad))
    k = np.ones(shp)
    # separable Gaussian built in the spatial domain, transformed below
    for ax, n in enumerate(shp):
        g = np.exp(-0.5 * (np.fft.fftfreq(n) * n / sigma_vox) ** 2)
        k = k * g.reshape([-1 if a == ax else 1 for a in range(len(shp))])
    K = np.fft.fftn(k)

    def conv(x):
        xp = np.zeros(shp)
        xp[tuple(slice(p, p + s) for p, s in zip(pad, sh))] = x
        return np.real(np.fft.ifftn(np.fft.fftn(xp) * K))[
            tuple(slice(p, p + s) for p, s in zip(pad, sh))
        ]

    w = weights * mask
    return conv(w * values) / np.maximum(conv(w), 1e-12 * w.max() + 1e-30)


def _decay_bases(te, fb, r2s):
    """Per R2* of r2s: (basis B [n_echo, 2] of the decaying water and fat signals, inverse of B^H B)."""
    bases = []
    for r in r2s:
        d = np.exp(-r * te)
        B = np.stack([d, d * fb], 1)
        bases.append((B, np.linalg.inv(B.conj().T @ B)))
    return bases


def _cost_over_fields(Yc, te, fb, fields, r2s, sign):
    """VARPRO residual ||y||^2 - z^H G^-1 z minimized over the R2* grid, for every field: [n_field, n_vox]."""
    e2 = np.sum(np.abs(Yc) ** 2, 0)
    E = np.exp(-1j * sign * 2 * np.pi * np.outer(fields, te))  # [n_field, n_echo]
    out = np.full((len(fields), Yc.shape[1]), np.inf)
    for B, Gi in _decay_bases(te, fb, r2s):
        z0 = (np.conj(B[:, 0])[None] * E) @ Yc
        z1 = (np.conj(B[:, 1])[None] * E) @ Yc
        q = (
            Gi[0, 0].real * np.abs(z0) ** 2
            + Gi[1, 1].real * np.abs(z1) ** 2
            + 2 * np.real(Gi[0, 1] * np.conj(z0) * z1)
        )
        np.minimum(out, e2 - q, out=out)
    return out


def _amplitudes(Y, te, fb, field, r2, sign):
    """Complex water and fat amplitudes and residual at given per-voxel field and R2* ([n_echo, n_vox] data)."""
    Yd = Y * np.exp(-1j * sign * 2 * np.pi * np.outer(te, field))
    dd = np.exp(-np.outer(te, r2))
    B0 = dd
    B1 = dd * fb[:, None]
    g00 = np.sum(np.abs(B0) ** 2, 0)
    g11 = np.sum(np.abs(B1) ** 2, 0)
    g01 = np.sum(B0.conj() * B1, 0)
    z0 = np.sum(B0.conj() * Yd, 0)
    z1 = np.sum(B1.conj() * Yd, 0)
    det = g00 * g11 - np.abs(g01) ** 2
    w = (g11 * z0 - g01 * z1) / det
    f = (g00 * z1 - np.conj(g01) * z0) / det
    return w, f, np.sum(np.abs(Yd - B0 * w - B1 * f) ** 2, 0), (Yd, B0, B1, g00, g11, g01)


def fit_fat_water(
    signal,
    te_s,
    offsets_hz,
    amplitudes=FAT_AMPLITUDES,
    mask=None,
    sign=1,
    field_range_hz=None,
    field_step_hz=None,
    r2s_grid=None,
    smooth_sigma_vox=None,
    n_iter=4,
    penalty=2.0,
    chunk=20000,
):
    """Water-fat separation of complex multi-echo images signal [n_echo, ...] (echo axis FIRST, te_s in seconds):
    a dict of maps [...] with water_real, fat_real (use these in fat_fraction), r2s (1/s), field_hz, residual,
    r2s_at_grid_edge, pdff_uncorrected (%), water, fat (complex) and phase0 (rad).
    Arguments: signal after ONE phase-preserving coil combination (one curve [n_echo] gives 0-d results); te_s of
    len n_echo; offsets_hz = fat_offsets_hz(b0_t), amplitudes of the same peaks (default FAT_AMPLITUDES, for the
    default peaks only); mask bool [...]; sign = +1 when phase grows as +2 pi f TE (module docstring; convention
    unknown: fit both signs and keep the one with the lower median 'residual').
    Returned: water_real, fat_real are signed real amplitudes after removing the common phase phase0; water, fat
    the unconstrained complex ones; pdff_uncorrected the signal fraction without T1 correction; residual =
    sqrt(residual energy / signal energy) of the complex fit; r2s_at_grid_edge marks R2* at an end of r2s_grid
    (R2* and PDFF are biased there; a warning above 5 % of the mask).
    Field grid: one alias period 1/min(dTE) unless field_range_hz=(lo, hi) is given; step field_step_hz (default
    range/400, at least 0.5 Hz). With uniform echo spacing the model is periodic in the field, so field_hz is
    defined modulo 1/dTE and comes back wrapped into +-0.5/dTE (PDFF and R2* do not depend on the alias); with
    non-uniform spacing pass field_range_hz when the field can exceed +-0.5/min(dTE). r2s_grid: R2* candidates in
    1/s (default 0 to 400 in steps of 20), refined to 0.5.
    Each voxel chooses among the local minima of its residual over the field the one minimizing
    log(cost / min cost) + penalty ((psi - smooth field) / |main fat offset|)^2, with the smooth field re-estimated
    n_iter times by magnitude- and confidence-weighted Gaussian smoothing (smooth_sigma_vox, default 1/8 of the
    largest dimension). On a grid of one alias period the smoothing is a circular mean and the distance is taken
    modulo the period (Mardia & Jupp, Directional Statistics, 2000), so a field that crosses +-0.5/dTE is handled.
    Needs at least 4 echoes with R2* free; with 3 echoes pass a single fixed value in r2s_grid. Works in voxel
    chunks (memory ~ n_field x chunk). ValueError when the first axis is not len(te_s) or te_s exceeds 1 s."""
    Y = np.asarray(signal, complex)
    te = np.asarray(te_s, float)
    if te.ndim != 1 or Y.ndim < 1 or Y.shape[0] != te.size:
        raise ValueError(
            f"fit_fat_water: signal must be [n_echo, ...] with the echo axis FIRST and n_echo = "
            f"len(te_s) = {te.size}; got shape {Y.shape} (echoes on the last axis: np.moveaxis(signal, -1, 0))"
        )
    if te.max() > 1:
        raise ValueError(
            f"fit_fat_water: te_s must be in seconds; the largest value {te.max():g} is above 1 s, "
            f"which no gradient-echo train reaches (milliseconds?)"
        )
    curve = Y.ndim == 1
    if curve:
        Y = Y[:, None]
    sh = Y.shape[1:]
    if len(te) < 4 and (r2s_grid is None or np.size(r2s_grid) > 1):
        raise ValueError(
            "fewer than 4 echoes cannot separate water, fat, field and R2*: fix R2* (r2s_grid=[value])"
        )
    msk = np.ones(sh, bool) if mask is None else np.asarray(mask, bool)
    if msk.shape != sh:
        raise ValueError(
            f"fit_fat_water: mask shape {msk.shape} must equal signal.shape[1:] = {sh} ([n_echo, ...] layout)"
        )
    Yv = Y.reshape(len(te), -1)[:, msk.ravel()]
    nv = Yv.shape[1]
    fb = fat_basis(te, offsets_hz, amplitudes, sign)
    a = np.asarray(amplitudes, float)
    fmain = abs(np.asarray(offsets_hz, float)[np.argmax(a)])
    # period of the model in the field when the echo spacing is uniform
    period = 1.0 / np.min(np.diff(np.sort(te)))
    if field_range_hz is None:
        field_range_hz = (-0.5 * period, 0.5 * period)
    step = field_step_hz or max(0.5, (field_range_hz[1] - field_range_hz[0]) / 400)
    fields = np.arange(field_range_hz[0], field_range_hz[1] + 1e-9, step)
    r2_coarse = np.asarray(
        r2s_grid if r2s_grid is not None else np.linspace(0, 400, 21), float
    ).ravel()
    periodic = abs((field_range_hz[1] - field_range_hz[0]) - period) < 2 * step

    def wrapped(d):
        """The field difference d modulo the period, in -period / 2 to period / 2."""
        return (d + 0.5 * period) % period - 0.5 * period

    K = 4
    cand_f = np.full((K, nv), np.nan)
    cand_c = np.full((K, nv), np.inf)
    cmin = np.zeros(nv)
    conf = np.zeros(nv)
    for s0 in range(0, nv, chunk):
        sl = slice(s0, min(nv, s0 + chunk))
        cost = _cost_over_fields(Yv[:, sl], te, fb, fields, r2_coarse, sign)
        # Exact data leave e2 - q at round-off of either sign, and the logarithm below is then NaN. The floor 1e-12 e2
        # is the residual of a noise SD of 1e-6 of the signal: above round-off, below any measurement.
        cost = np.maximum(cost, 0.0) + 1e-12 * np.sum(np.abs(Yv[:, sl]) ** 2, 0)[None]
        is_min = (cost <= np.roll(cost, 1, 0)) & (cost <= np.roll(cost, -1, 0))
        if not periodic:
            is_min[0] = cost[0] <= cost[1]
            is_min[-1] = cost[-1] <= cost[-2]
        cm = cost.min(0) + 1e-30
        best = fields[np.argmin(cost, 0)]
        dist = np.abs(
            wrapped(fields[:, None] - best[None, :])
            if periodic
            else fields[:, None] - best[None, :]
        )
        c2 = np.where(dist > 0.5 * fmain, cost, np.inf).min(0)  # best fit at least fmain/2 away
        conf[sl] = np.clip(np.log(c2 / cm), 0, 5)
        cmin[sl] = cm
        mc = np.where(is_min, cost, np.inf)
        idx = np.argsort(mc, 0)[:K]
        cand_f[:, sl] = fields[idx]
        cand_c[:, sl] = np.take_along_axis(mc, idx, 0)
    amp = np.sqrt(np.sum(np.abs(Yv) ** 2, 0))
    sigma = smooth_sigma_vox or max(sh) / 8.0
    psi = cand_f[0].copy()
    full = np.zeros(sh)
    mskf = msk.astype(float)
    for _ in range(n_iter):
        full[:] = 0
        full[msk] = psi
        wmap = np.zeros(sh)
        wmap[msk] = amp**2 * conf
        if periodic:
            # The field is known only modulo the alias period: next to the wrap line the neighbours sit at the other
            # end of the range, and their plain mean is near zero, far from both. Average the phasor instead.
            ang = 2 * np.pi * full / period
            fsm = (
                period
                / (2 * np.pi)
                * np.arctan2(
                    _smooth(np.sin(ang), wmap, mskf, sigma), _smooth(np.cos(ang), wmap, mskf, sigma)
                )
            )[msk]
            dpsi = wrapped(cand_f - fsm[None])
        else:
            fsm = _smooth(full, wmap, mskf, sigma)[msk]
            dpsi = cand_f - fsm[None]
        with np.errstate(divide="ignore", invalid="ignore"):
            J = np.where(
                np.isfinite(cand_c),
                np.log(cand_c / cmin[None]) + penalty * (dpsi / fmain) ** 2,
                np.inf,
            )
        psi = np.take_along_axis(cand_f, np.argmin(J, 0)[None], 0)[0]
        conf = np.ones_like(conf)
    # refinement: field on a fine grid around the chosen candidate (R2* on the coarse grid), then R2* at 0.5 1/s
    bf = psi.copy()
    rr = np.zeros(nv)
    for s0 in range(0, nv, chunk):
        sl = slice(s0, min(nv, s0 + chunk))
        Yc = Yv[:, sl]
        e2 = np.sum(np.abs(Yc) ** 2, 0)
        bestc = np.full(Yc.shape[1], np.inf)
        f0 = psi[sl]
        fbest = f0.copy()
        rbest = np.zeros(Yc.shape[1])
        bases = _decay_bases(te, fb, r2_coarse)
        for df in np.arange(-2 * step, 2 * step + 1e-9, step / 4):
            Yd = Yc * np.exp(-1j * sign * 2 * np.pi * np.outer(te, f0 + df))
            for r, (B, Gi) in zip(r2_coarse, bases):
                z = B.conj().T @ Yd
                c = e2 - np.real(np.sum(z.conj() * (Gi @ z), 0))
                t = c < bestc
                bestc[t] = c[t]
                fbest[t] = f0[t] + df
                rbest[t] = r
        rstep = (r2_coarse[1] - r2_coarse[0]) if len(r2_coarse) > 1 else 0.0
        bestc[:] = np.inf
        rfine = rbest.copy()
        for dr in np.arange(-rstep, rstep + 1e-9, 0.5) if rstep else [0.0]:
            rv = np.clip(rbest + dr, 0, None)
            _, _, c, _ = _amplitudes(Yc, te, fb, fbest, rv, sign)
            t = c < bestc
            bestc[t] = c[t]
            rfine[t] = rv[t]
        bf[sl] = fbest
        rr[sl] = rfine
    wv, fv, res2, (Yd, B0, B1, g00, g11, g01) = _amplitudes(Yv, te, fb, bf, rr, sign)
    # common phase: water and fat share the phase at TE = 0, so fit REAL amplitudes after removing it. Unlike
    # |F| / (|W| + |F|), this keeps PDFF unbiased near 0 % and 100 % fat at moderate SNR.
    phi = np.angle(wv + fv)
    h00 = g00.real
    h11 = g11.real
    h01 = np.real(g01)
    for _ in range(3):
        ye = Yd * np.exp(-1j * phi)[None]
        r0 = np.real(np.sum(B0.conj() * ye, 0))
        r1 = np.real(np.sum(B1.conj() * ye, 0))
        dr_ = h00 * h11 - h01**2
        wr = (h11 * r0 - h01 * r1) / dr_
        fr = (h00 * r1 - h01 * r0) / dr_
        phi = np.angle(np.sum(np.conj(B0 * wr + B1 * fr) * Yd, 0))
    out = {
        k: np.zeros(sh, complex if k in ("water", "fat") else float)
        for k in ("water", "fat", "water_real", "fat_real", "phase0", "r2s", "field_hz", "residual")
    }
    out["water"][msk] = wv
    out["fat"][msk] = fv
    out["r2s"][msk] = rr
    out["field_hz"][msk] = bf
    out["water_real"][msk] = wr
    out["fat_real"][msk] = fr
    out["phase0"][msk] = phi
    out["residual"][msk] = np.sqrt(np.maximum(res2, 0.0)) / np.maximum(amp, 1e-300)
    out["pdff_uncorrected"] = fat_fraction(out["water_real"], out["fat_real"])
    r2lo, r2hi = r2_coarse.min(), r2_coarse.max()  # a single fixed R2* has no grid end
    edge = (
        ((rr >= r2hi) | ((r2lo > 0) & (rr <= r2lo))) if len(r2_coarse) > 1 else np.zeros(nv, bool)
    )
    out["r2s_at_grid_edge"] = np.zeros(sh, bool)
    out["r2s_at_grid_edge"][msk] = edge
    if nv and edge.mean() > 0.05:
        warnings.warn(
            f"fit_fat_water: R2* is at an end of r2s_grid ({r2lo:g} to {r2hi:g} 1/s) in {100 * edge.mean():.0f} % "
            f"of the mask (map r2s_at_grid_edge); R2* and PDFF are biased there: pass a wider r2s_grid",
            stacklevel=2,
        )
    return {k: v.reshape(()) for k, v in out.items()} if curve else out


def _spgr(flip_deg, tr_s, t1_s, b1):
    a = np.deg2rad(flip_deg) * np.asarray(b1, float)
    e1 = np.exp(-tr_s / t1_s)
    return np.sin(a) * (1 - e1) / (1 - np.cos(a) * e1)


def spgr_weight(flip_deg, tr_s, t1_s, b1=1.0):
    """Steady-state spoiled-GRE signal per unit proton density: sin(a) (1 - E1) / (1 - cos(a) E1), a = flip x b1.
    flip_deg in degrees; tr_s and t1_s in seconds (a warning above 100: the weight depends on tr_s / t1_s only, so
    it is right when both are in the same unit); b1 = actual / nominal flip angle (scalar or map)."""
    if np.any(np.asarray(tr_s) > 100) or np.any(np.asarray(t1_s) > 100):
        warnings.warn(
            "spgr_weight: tr_s and t1_s above 100: seconds are expected; the weight is right only if both "
            "are in the same unit",
            stacklevel=2,
        )
    return _spgr(flip_deg, tr_s, t1_s, b1)


def fat_fraction(
    water, fat, flip_deg=None, tr_s=None, t1_water_s=None, t1_fat_s=None, b1=1.0, clip=True
):
    """PDFF in percent, F / (W + F) (array), from the REAL maps water = water_real, fat = fat_real of fit_fat_water.
    Real inputs (common phase removed) are used with their signs, which keeps the estimate unbiased near 0 % and
    100 %. Complex inputs fall back to magnitudes, |F| / (|W| + |F|), biased upward near 0 % and downward near
    100 % at low SNR, with a warning. With flip_deg (degrees), tr_s and both T1 values t1_water_s, t1_fat_s
    (seconds) the spoiled-GRE T1/flip weighting is removed (b1 = actual / nominal flip, scalar or map; one warning
    for a time above 100, where the correction is right only if all three are in the same unit, else for tr_s
    above 1 s); without them the result is a signal fat fraction. clip limits the result to [0, 100]."""
    if np.iscomplexobj(water) or np.iscomplexobj(fat):
        warnings.warn(
            "fat_fraction: complex input, falling back to magnitudes |F| / (|W| + |F|), biased near 0 % and "
            "100 %; pass water_real and fat_real of fit_fat_water",
            stacklevel=2,
        )
        W = np.abs(water).astype(float)
        F = np.abs(fat).astype(float)
    else:
        W = np.asarray(water, float)
        F = np.asarray(fat, float)
    if flip_deg is not None:
        if tr_s is None or t1_water_s is None or t1_fat_s is None:
            raise ValueError(
                "fat_fraction: the T1 correction needs flip_deg (degrees), tr_s, t1_water_s and t1_fat_s (seconds)"
            )
        if any(np.any(np.asarray(t) > 100) for t in (tr_s, t1_water_s, t1_fat_s)):
            warnings.warn(
                "fat_fraction: tr_s, t1_water_s or t1_fat_s above 100: seconds are expected; the T1 correction "
                "is right only if all three are in the same unit",
                stacklevel=2,
            )
        elif np.max(tr_s) > 1:
            warnings.warn(
                f"fat_fraction: tr_s = {np.max(tr_s):g} s is unusually long for a spoiled GRE; the unit is "
                f"seconds (a TR in milliseconds removes the T1 correction without an error)",
                stacklevel=2,
            )
        W = W / np.maximum(_spgr(flip_deg, tr_s, t1_water_s, b1), 1e-12)
        F = F / np.maximum(_spgr(flip_deg, tr_s, t1_fat_s, b1), 1e-12)
    tot = W + F
    ff = 100.0 * F / np.where(np.abs(tot) > 1e-30, tot, 1e-30)
    return np.clip(ff, 0, 100) if clip else ff
