"""MRFoundry single-voxel MR spectroscopy helpers (numpy/scipy; tested in test_mrs_lib.py).

Conventions: an FID is complex with time on the LAST axis, sample k at t = k * dwell_s (seconds); f0_hz is the
spectrometer frequency in Hz. A resonance at delta ppm evolves as exp(+2 pi i (delta - carrier_ppm) f0_hz 1e-6 t) and
spectrum(fid) places it at +delta on ppm_axis; data with the opposite sign: pass np.conj(fid). A noise SD is that of
ONE real component. Metabolite and water data must be in the SAME physical units: divide each by its stored scale
factor and by the number of transients if they were summed. A basis FID stands for 1 mmol/L of the metabolite with
signal 1 per proton at t = 0 (basis_from_peaks builds one).

Chain: preprocess_svs (= combine_coils -> spectral_registration of each series -> mean -> eddy_current_correction)
-> lcm_fit -> water_amplitude -> relaxation_attenuation -> water_referenced_concentration (Near et al., NMR Biomed
2021; Gasparovic et al., MRM 2006).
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

import numpy as np

WATER_MMOL_PER_KG = 55510.0  # mmol of water in 1 kg of water


def _tail_noise_sd(x):
    """Noise SD of one real component along the last axis: RMS successive difference over the last quarter of the
    points, divided by 2 (von Neumann et al., Ann Math Stat 1941). A smooth signal cancels in the difference.
    Assumes noise that is white at the sampling rate and lines away from the carrier decayed in that quarter."""
    x = np.asarray(x, complex)
    n = x.shape[-1]
    d = np.diff(x[..., n - max(n // 4, 2) :], axis=-1)
    return np.sqrt(np.mean(np.abs(d) ** 2, axis=-1)) / 2


def ppm_axis(n, dwell_s, f0_hz, carrier_ppm):
    """ppm of each point of spectrum(fid) (fftshifted, increasing frequency).

    n points, dwell_s in seconds, f0_hz in Hz, carrier_ppm: the ppm value at 0 Hz (the receiver frequency)."""
    return carrier_ppm + np.fft.fftshift(np.fft.fftfreq(n, dwell_s)) / (f0_hz * 1e-6)


def spectrum(fid):
    """Spectrum of fid [..., n_points] with the first point halved (avoids a baseline offset), fftshifted."""
    f = np.array(fid, dtype=complex, copy=True)
    f[..., 0] *= 0.5
    return np.fft.fftshift(np.fft.fft(f, axis=-1), axes=-1)


def combine_coils(fids, water_fids, noise_sd=None):
    """Combine the coils of both series with ONE set of weights from the water reference (S/N^2 weights).

    fids [..., n_coils, n_points] (metabolite transients) and water_fids [..., n_coils, n_points] (unsuppressed
    water of the same voxel, same coil order and receiver setup). noise_sd [n_coils] (or one number for equal
    noise): noise SD of one transient per coil; default: successive differences over the last quarter of fids
    (needs white noise and decayed signal there; simulated data without noise: pass noise_sd).
    Weights w_c = conj(h_c) / noise_sd_c^2, scaled to sum |w_c|^2 = 1, phased so that the combined mean water
    starts real and positive (Hall et al., NeuroImage 2014). h_c: coil amplitudes of the mean water FID, the first
    singular vector of its noise-scaled [n_coils, n_points] matrix (Rodgers and Robson, MRM 2010, with a diagonal
    noise covariance), so no single time point decides. Valid when the water reference has high SNR and the noise
    is uncorrelated between coils; with a known covariance psi = L L^H, whiten both series first (inv(L) on the
    coil axis), which makes these weights the optimum. The same weights go to both series, so
    metabolite-to-water ratios are unchanged.
    Returns (combined fids [..., n_points], combined water_fids, weights [n_coils]); combined = sum_c w_c x_c."""
    F = np.asarray(fids, complex)
    W = np.asarray(water_fids, complex)
    if F.ndim < 2 or W.ndim < 2 or F.shape[-2] != W.shape[-2]:
        raise ValueError(
            "fids and water_fids must be [..., n_coils, n_points] with the same n_coils, "
            f"got {F.shape} and {W.shape}"
        )
    nc = F.shape[-2]
    if noise_sd is None:
        sd = np.sqrt(np.mean(_tail_noise_sd(F).reshape(-1, nc) ** 2, axis=0))
        if np.all(sd == 0):  # noiseless input: equal noise
            sd = np.ones(nc)
    else:
        sd = np.broadcast_to(np.asarray(noise_sd, float), (nc,))
    if not (np.all(np.isfinite(sd)) and np.all(sd > 0)):
        raise ValueError(
            f"noise SD must be positive for every coil, got {sd}: remove a channel without noise "
            "(dead channel) or pass noise_sd"
        )
    wmean = W.reshape(-1, nc, W.shape[-1]).mean(0)
    u = np.linalg.svd(wmean / sd[:, None], full_matrices=False)[0][:, 0]
    w = np.conj(u) / sd
    w = w / np.sqrt(np.sum(np.abs(w) ** 2))
    w = w * np.exp(-1j * np.angle(w @ wmean[:, 0]))
    return np.einsum("c,...ct->...t", w, F), np.einsum("c,...ct->...t", w, W), w


def spectral_registration(fids, dwell_s, t_max=0.2, reference=None):
    """Frequency and phase alignment of transients [n_transients, n_points] of ONE channel (Near et al., MRM 2015).

    Least squares on the FID up to t_max seconds (dwell_s in seconds) against reference ([n_points]; default: the
    mean of the transients). Coil arrays: combine_coils first. Returns (aligned fids, frequency shifts in Hz,
    phase shifts in rad) with aligned = fid * exp(-i (2 pi df t + phi))."""
    from scipy.optimize import least_squares

    F = np.asarray(fids, complex)
    if F.ndim != 2:
        raise ValueError(
            f"fids must be [n_transients, n_points] of one channel, got shape {F.shape}; combine a "
            "[n_transients, n_coils, n_points] array with combine_coils first"
        )
    n = F.shape[-1]
    t = np.arange(n) * dwell_s
    k = t <= t_max
    if k.sum() < 4:
        raise ValueError(
            f"t_max={t_max} s holds {int(k.sum())} samples at dwell_s={dwell_s} (dwell_s is in seconds; "
            "the alignment needs at least 4 samples)"
        )
    ref = F.mean(0) if reference is None else np.asarray(reference, complex)
    dfs, phs, out = [], [], []
    for x in F:

        def res(p):
            d = x[k] * np.exp(-1j * (2 * np.pi * p[0] * t[k] + p[1])) - ref[k]
            return np.r_[d.real, d.imag]

        p0 = [0.0, np.angle(np.vdot(ref[k], x[k]))]
        p = least_squares(res, p0, x_scale=[1.0, 0.1]).x
        dfs.append(p[0])
        phs.append(p[1])
        out.append(x * np.exp(-1j * (2 * np.pi * p[0] * t + p[1])))
    return np.array(out), np.array(dfs), np.array(phs)


def eddy_current_correction(fid, water_fid, min_snr=10.0, remove_linear=False, noise_sd=None):
    """Remove the time-varying phase of eddy currents with the water reference (Klose, MRM 1990).

    fid [..., n_points] and water_fid [n_points]: averaged, coil-combined FIDs of the same voxel. Valid when both
    were acquired with the same gradients and timing (the same phase phi_ec(t) on both), combined with the same
    coil weights, and the water has high SNR. Both are multiplied by exp(-i phi_ec(t)), phi_ec = unwrapped water
    phase minus its straight line (|water|^2 weights). remove_linear=False keeps that line (constant phase and
    water offset frequency), so the ppm axis and carrier_ppm stay valid; remove_linear=True subtracts the whole
    water phase as in the paper: the water resonance becomes 0 Hz with zero phase in both FIDs.
    The water phase is used up to the first sample with |water| < min_snr * noise_sd (phase SD 1 / min_snr =
    0.1 rad at the default); later samples follow the straight line of the second half of the used ones.
    noise_sd: of water_fid; default: successive differences over its last quarter (white noise assumed).
    Returns (fid, water_fid, info) corrected; info: phase_term_rad (|water|^2-weighted RMS of phi_ec; 0 without
    eddy currents), slope_rad_per_point (of the line), n_points (samples used), noise_sd."""
    x = np.asarray(fid, complex)
    w = np.asarray(water_fid, complex)
    if w.ndim != 1 or x.shape[-1] != w.shape[0]:
        raise ValueError(
            "water_fid must be one averaged FID [n_points] of the length of fid, "
            f"got {w.shape} and {x.shape}"
        )
    mag = np.abs(w)
    n = len(w)
    k = np.arange(n)
    sd = float(_tail_noise_sd(w)) if noise_sd is None else float(noise_sd)
    low = np.flatnonzero(~(mag > min_snr * sd))
    m = int(low[0]) if len(low) else n
    if m < 4:
        raise ValueError(
            f"water_fid is above min_snr * noise_sd = {min_snr} * {sd:.3g} for only {m} samples from "
            "t = 0; the correction needs a water reference with high SNR (or pass noise_sd)"
        )
    phi = np.unwrap(np.angle(w[:m]))
    line = np.polyfit(k[:m], phi, 1, w=mag[:m])
    ec = phi - np.polyval(line, k[:m])
    full = np.r_[phi, np.polyval(np.polyfit(k[m // 2 : m], phi[m // 2 :], 1), k[m:])]
    corr = np.exp(-1j * (full if remove_linear else full - np.polyval(line, k)))
    info = dict(
        phase_term_rad=float(np.sqrt(np.sum(mag[:m] ** 2 * ec**2) / np.sum(mag[:m] ** 2))),
        slope_rad_per_point=float(line[0]),
        n_points=m,
        noise_sd=sd,
    )
    return x * corr, w * corr, info


def preprocess_svs(
    metab_fids, water_fids, dwell_s, noise_sd=None, t_max=0.2, min_snr=10.0, remove_linear=False
):
    """Raw transients to the two averaged FIDs for lcm_fit and water_amplitude, one step after the other.

    combine_coils -> spectral_registration of each series (to its own mean, up to t_max) -> mean over transients
    -> eddy_current_correction (the steps recommended by Near et al., NMR Biomed 2021).
    metab_fids [n_transients, n_coils, n_points] and
    water_fids [n_water, n_coils, n_points], both already in the same physical units; without a coil axis
    ([n_transients, n_points]) the combination is skipped. dwell_s in seconds. noise_sd, t_max, min_snr and
    remove_linear go to combine_coils, spectral_registration and eddy_current_correction; their validity
    conditions apply. Returns (metab_fid [n_points], water_fid [n_points], info); info: weights (None without a
    coil axis), metab_shift_hz, metab_phase_rad, water_shift_hz, water_phase_rad (per transient), phase_term_rad,
    water_offset_hz (slope of the straight line of the water phase: water minus receiver frequency, plus the
    early eddy-current shift), n_points_water, water_noise_sd, metab_noise_sd (of the averaged FIDs)."""
    M = np.asarray(metab_fids, complex)
    W = np.asarray(water_fids, complex)
    weights = None
    if M.ndim == 3:
        M, W, weights = combine_coils(M, W[None] if W.ndim == 2 else W, noise_sd)
    elif M.ndim == 2 and W.ndim == 1:
        W = W[None]
    if M.ndim != 2 or W.ndim != 2 or M.shape[-1] != W.shape[-1]:
        raise ValueError(
            "metab_fids and water_fids must be [n_transients, n_coils, n_points] (or [n_transients, "
            f"n_points]) with the same n_points, got {np.shape(metab_fids)} and {np.shape(water_fids)}"
        )
    M, dfm, phm = spectral_registration(M, dwell_s, t_max)
    W, dfw, phw = spectral_registration(W, dwell_s, t_max)
    m, w, ecc = eddy_current_correction(M.mean(0), W.mean(0), min_snr, remove_linear)
    info = dict(
        weights=weights,
        metab_shift_hz=dfm,
        metab_phase_rad=phm,
        water_shift_hz=dfw,
        water_phase_rad=phw,
        phase_term_rad=ecc["phase_term_rad"],
        water_offset_hz=ecc["slope_rad_per_point"] / (2 * np.pi * dwell_s),
        n_points_water=ecc["n_points"],
        water_noise_sd=ecc["noise_sd"],
        metab_noise_sd=float(_tail_noise_sd(m)),
    )
    return m, w, info


def water_amplitude(
    fid, dwell_s, t_window=(0.002, 0.15), noise_sd=None, min_snr=10.0, return_info=False
):
    """Time-zero amplitude of an averaged unsuppressed water FID [n_points], in the units of fid.

    Fit of log|s(t)| = log A - a t - b t^2 (Voigt decay) over t_window (seconds; dwell_s in seconds), extrapolated
    to t = 0. Only samples before the first one with |s| < min_snr * noise_sd are used: the magnitude of noise is
    positive, so a window that reaches the noise floor gives too large an amplitude (Rician bias of |s| at
    min_snr = 10: 1 / (2 min_snr^2) = 0.5 %). noise_sd: of fid; default: successive differences over its last
    quarter (white noise assumed). Raises when fewer than 4 samples remain (3 parameters).
    return_info=True: (amplitude, dict(n_points, t_last_s, noise_sd))."""
    s = np.abs(np.asarray(fid, complex))
    t = np.arange(len(s)) * dwell_s
    k = (t >= t_window[0]) & (t <= t_window[1]) & (s > 0)
    if k.sum() < 4:
        raise ValueError(
            f"t_window={tuple(t_window)} s holds {int(k.sum())} samples at dwell_s={dwell_s} (dwell_s is "
            "in seconds; the fit needs at least 4 samples in the window)"
        )
    sd = float(_tail_noise_sd(fid)) if noise_sd is None else float(noise_sd)
    low = np.flatnonzero(k & (s < min_snr * sd))
    if len(low):
        k = k & (np.arange(len(s)) < low[0])
        if k.sum() < 4:
            raise ValueError(
                f"only {int(k.sum())} samples of the window t_window={tuple(t_window)} s are above "
                f"min_snr * noise_sd = {min_snr} * {sd:.3g}: the water signal is at the noise floor "
                "(start the window earlier or average more)"
            )
    A = np.stack([np.ones(k.sum()), -t[k], -(t[k] ** 2)], 1)
    c = np.linalg.lstsq(A, np.log(s[k]), rcond=None)[0]
    amp = float(np.exp(c[0]))
    return (
        (amp, dict(n_points=int(k.sum()), t_last_s=float(t[k][-1]), noise_sd=sd))
        if return_info
        else amp
    )


def relaxation_attenuation(tr, te, t1, t2):
    """Signal fraction left after relaxation, (1 - exp(-tr/t1)) exp(-te/t2), all four in the SAME time unit.

    tr, te: repetition and echo time of the acquisition (tr=np.inf: fully relaxed); t1, t2: of the species
    (scalars or arrays). Gives metab_attenuation and each entry of water_attenuations of
    water_referenced_concentration. Warns when te/t2 > 15 (exp(-15) = 3e-7, nothing left to measure) and when a
    finite tr/t1 > 200, one warning each: ms mixed with seconds gives 1000 times a real ratio. The value is
    returned as computed: a short-T2 pool at a long te or a doped phantom (t1 0.04 s at tr 10 s) has such ratios."""
    tr, te, t1, t2 = (np.asarray(v, float) for v in (tr, te, t1, t2))
    long_te, long_tr = bool(np.any(te / t2 > 15)), bool(np.any((tr / t1 > 200) & np.isfinite(tr)))
    if long_te or long_tr:
        import warnings

        both = (
            f"(te/t2 up to {float(np.max(te / t2)):.3g}, tr/t1 up to {float(np.max(tr / t1)):.3g}): "
            "give tr, te, t1 and t2 in the same time unit (all seconds or all ms)"
        )
        if long_te:
            warnings.warn(
                f"relaxation_attenuation: te/t2 above 15, less than 3e-7 of the signal is left {both}",
                stacklevel=2,
            )
        if long_tr:
            warnings.warn(f"relaxation_attenuation: tr/t1 above 200 {both}", stacklevel=2)
    return (1 - np.exp(-tr / t1)) * np.exp(-te / t2)


def water_referenced_concentration(
    metab_amplitude,
    water_amp,
    metab_attenuation,
    fractions,
    water_contents_mM,
    water_attenuations,
    water_protons=2,
    metabolite_compartments=("gm", "wm"),
    basis_protons=None,
    metabolite_protons=None,
    unit="molar",
):
    """Water-referenced concentration (Gasparovic et al., MRM 2006) from an amplitude fitted with a basis that
    stands for 1 mmol/L of the metabolite with signal 1 per proton at t = 0 (all its protons).

    metab_amplitude: fitted multiple of that basis (lcm_fit 'amplitudes'); water_amp: time-zero water amplitude in
    the same units (water_amplitude). metab_attenuation and each entry of water_attenuations:
    relaxation_attenuation(tr, te, t1, t2) of that acquisition and species. fractions (volume fractions of the
    voxel; a warning unless they sum to 1 or 100 within 2 %, the rounding of three fractions to 0.01),
    water_contents_mM (mmol of water per litre of the compartment; pure water 55510) and water_attenuations:
    dicts keyed by compartment ('gm', 'wm', 'csf').
    water_protons: protons per water molecule. metabolite_compartments: those that hold the metabolite (CSF has
    water but none). basis_protons (|basis FID(0)|, lcm_fit 'basis_protons') and metabolite_protons (count from
    the chemistry): when both are given and differ by more than 1 % (integer counts up to 50 differ by at least
    2 %) the basis breaks the convention above and a ValueError is raised.
    Water signal = water_protons * sum_c f_c W_c R_c per unit of signal per proton and mmol/L of voxel.
    unit='molar': mmol per litre of the metabolite_compartments volume. unit='molal': mmol per kg of water in
    those compartments, the definition of the paper (molar * sum_c f_c / sum_c (f_c W_c / 55510))."""
    wmax = max(water_contents_mM[c] for c in fractions)
    if wmax < 100:
        raise ValueError(
            "water_contents_mM must be in mmol of water per litre of compartment (pure water 55510, "
            f"brain tissue about 36000 to 43000), got at most {wmax:g}"
        )
    if unit not in ("molar", "molal"):
        raise ValueError(f"unit must be 'molar' or 'molal', got {unit!r}")
    if (
        basis_protons is not None
        and metabolite_protons is not None
        and np.any(
            np.abs(np.asarray(basis_protons, float) - metabolite_protons)
            > 0.01 * np.abs(metabolite_protons)
        )
    ):
        raise ValueError(
            f"basis_protons={basis_protons} but metabolite_protons={metabolite_protons}: the basis FID "
            "does not stand for 1 mmol/L with signal 1 per proton; rebuild it (basis_from_peaks) or "
            "rescale it"
        )
    total = sum(fractions.values())
    if abs(total - 1) > 0.02 and abs(total - 100) > 2:
        import warnings

        warnings.warn(
            f"fractions sum to {total:g}, not to 1 (or 100): a compartment that is left out (CSF?) "
            "biases the result",
            stacklevel=2,
        )
    denom = water_protons * sum(
        fractions[c] * water_contents_mM[c] * water_attenuations[c] for c in fractions
    )
    per_proton = water_amp / denom  # signal per proton per mmol/L of voxel volume
    # mmol per litre of voxel
    c_voxel = np.asarray(metab_amplitude, float) / (metab_attenuation * per_proton)
    if unit == "molal":
        return (
            c_voxel
            * WATER_MMOL_PER_KG
            / sum(fractions[c] * water_contents_mM[c] for c in metabolite_compartments)
        )
    tissue = sum(fractions[c] for c in metabolite_compartments)
    return c_voxel / tissue


def basis_from_peaks(peaks, n, dwell_s, f0_hz, carrier_ppm, linewidth_hz=1.0):
    """Basis FIDs for lcm_fit from lists of resonances: each stands for 1 mmol/L with signal 1 per proton at t = 0.

    peaks: dict name -> list of (ppm, protons). protons: a number, the count of equivalent protons of the group
    that gives the line, taken from the structure of the molecule (a line of a multiplet takes its share of the
    group, e.g. 1.5 and 1.5 for the doublet of a methyl group; anything but a number raises). Shifts and groups
    of the brain metabolites: Govindaraju V, Young K, Maudsley AA. Proton NMR chemical shifts and coupling
    constants for brain metabolites. NMR Biomed 2000;13(3):129-153. n points, dwell_s in seconds, f0_hz in Hz and
    carrier_ppm as for the data. Each line is
    protons * exp(+2 pi i (ppm - carrier_ppm) f0_hz 1e-6 t) * exp(-pi linewidth_hz t): Lorentzian FWHM linewidth_hz
    (default 1 Hz = 1 / (pi T2) for T2 = 0.32 s; keep it below the linewidth of the data, lcm_fit only broadens).
    All lines start in phase (no J evolution: for coupled spins at long echo times supply simulated basis FIDs).
    Returns (basis: dict name -> FID [n], protons: dict name -> total count = |FID(0)|)."""
    t = np.arange(n) * dwell_s
    basis, protons = {}, {}
    for name, plist in peaks.items():
        fid = np.zeros(n, complex)
        total = 0.0
        for ppm, nh in plist:
            try:
                numeric = not isinstance(nh, (str, bytes)) and bool(np.isfinite(float(nh)))
            except (TypeError, ValueError):
                numeric = False
            if not numeric:
                raise ValueError(
                    f"{name}: a number of protons is required for the line at {ppm} ppm, got {nh!r} "
                    "(the count of equivalent protons of the group, from the structure of the molecule)"
                )
            f = (ppm - carrier_ppm) * f0_hz * 1e-6
            if abs(f) > 0.5 / dwell_s:
                raise ValueError(
                    f"{name}: the line at {ppm} ppm is {f:.4g} Hz from the carrier, outside the bandwidth "
                    f"1/dwell_s = {1 / dwell_s:.4g} Hz (dwell_s in seconds, f0_hz in Hz)"
                )
            fid = fid + nh * np.exp(2j * np.pi * f * t)
            total += nh
        basis[name] = fid * np.exp(-np.pi * linewidth_hz * t)
        protons[name] = float(total)
    return basis, protons


def lcm_fit(
    fid,
    basis,
    dwell_s,
    f0_hz,
    carrier_ppm,
    ppm_range=(0.2, 4.2),
    baseline_knots=None,
    free_sign=(),
    max_shift_hz=15.0,
    n_starts=8,
    restarts=0,
):
    """Linear-combination fit of an averaged metabolite FID [n_points] with basis FIDs (dict name -> FID).

    Basis and fid share dwell_s (seconds), length, f0_hz (Hz), carrier_ppm and the frequency sign.
    Model (frequency domain, inside ppm_range): exp(i phi0) * sum_m c_m FT[B_m(t) exp(-(a + i 2 pi df) t - b t^2)]
    + smooth complex baseline (cubic B-splines; baseline_knots default one per 0.5 ppm). c_m >= 0 except names in
    free_sign. Nonlinear parameters (df Hz, phi0 rad, a >= 0 1/s, b >= 0 1/s^2) by Nelder-Mead (one run of at
    most 600 iterations) from the best of n_starts phase starts and shifts of 0 and +-max_shift_hz / 3; linear
    ones by bounded least squares. restarts: up to that many further runs from the last result with a fresh
    simplex, until a run lowers the cost by less than 1e-6 of it (a parameter then moves by about sqrt(1e-6 N) of
    its standard error, 3 % for N = 1000 fitted values); a warning if none does. restarts=0 (default) keeps the
    result of the single run, which can stall far from the minimum (seen with the Lorentzian term stuck at 0). It
    is only probed: the cost at +-1 and +-0.1 of the restart steps (1 Hz, 0.3 rad, 2 1/s, 20 1/s^2) along each
    parameter, 16 evaluations; one of them lower by more than 1e-6 of the cost shows that the result is no
    minimum and gives converged False with a warning. The iteration limit is no sign: runs that end at it are
    mostly at the minimum.
    Returns dict(amplitudes, df_hz, phase_rad, lorentz_1_s, gauss_1_s2, fit, baseline, residual, ppm, data,
    residual_sd, crlb_like, basis_protons, converged, cost) restricted to ppm_range. basis_protons: |basis FID(0)|
    per name, the proton count of a basis of 1 mmol/L with signal 1 per proton. converged: True or False with
    restarts > 0; with restarts=0 False (probe found a lower cost) or None (minimum not tested by a restart).
    cost: sum of squared residuals. Check the fit and residual figure."""
    from scipy.optimize import lsq_linear, minimize

    names = list(basis)
    n = len(fid)
    t = np.arange(n) * dwell_s
    ppm = ppm_axis(n, dwell_s, f0_hz, carrier_ppm)
    sel = (ppm >= ppm_range[0]) & (ppm <= ppm_range[1])
    if baseline_knots is None:
        baseline_knots = max(4, int(round((ppm_range[1] - ppm_range[0]) / 0.5)))
    if 2 * sel.sum() <= len(names) + 2 * (baseline_knots + 2):
        raise ValueError(
            f"ppm_range={tuple(ppm_range)} holds {int(sel.sum())} spectral points, too few for "
            f"{len(names)} basis FIDs and {baseline_knots} baseline knots: check dwell_s (seconds), "
            "f0_hz (Hz) and carrier_ppm"
        )
    if any(len(basis[k]) != n for k in names):
        raise ValueError(
            f"every basis FID must have the {n} points of fid, "
            f"got {sorted({len(basis[k]) for k in names})}"
        )
    y = spectrum(fid)[sel]
    B = np.array([np.asarray(basis[k], complex) for k in names])
    x = ppm[sel]
    edges = np.linspace(x.min(), x.max(), baseline_knots)
    h = edges[1] - edges[0]

    def bspline(u):  # cubic B-spline basis on uniform knots
        cols = []
        for c in np.r_[edges[0] - h, edges, edges[-1] + h]:
            z = np.abs((u - c) / h)
            cols.append(
                np.where(z < 1, 2 / 3 - z**2 + z**3 / 2, np.where(z < 2, (2 - z) ** 3 / 6, 0.0))
            )
        return np.stack(cols, 1)

    S = bspline(x)
    lo = np.array(
        [-np.inf if k in free_sign else 0.0 for k in names] + [-np.inf] * (2 * S.shape[1])
    )
    hi = np.full(len(lo), np.inf)

    def design(p):
        df, ph, a, b = p[0], p[1], abs(p[2]), abs(p[3])
        mod = np.exp(-(a + 2j * np.pi * df) * t - b * t**2) * np.exp(1j * ph)
        return spectrum(B * mod[None])[:, sel].T  # [n_points, n_basis]

    def solve(p):
        M = design(p)
        A = np.hstack([M, S.astype(complex), 1j * S])
        Ar = np.vstack([A.real, A.imag])
        yr = np.r_[y.real, y.imag]
        sol = lsq_linear(Ar, yr, bounds=(lo, hi), method="bvls" if Ar.shape[1] < 60 else "trf")
        return sol.x, Ar, yr, M

    def cost(p):
        xx, Ar, yr, _ = solve(p)
        r = Ar @ xx - yr
        return float(r @ r)

    best = None
    for ph0 in np.linspace(-np.pi, np.pi, n_starts, endpoint=False):
        for df0 in (-max_shift_hz / 3, 0.0, max_shift_hz / 3):
            p0 = np.array([df0, ph0, 2.0, 10.0])
            c0 = cost(p0)
            if best is None or c0 < best[0]:
                best = (c0, p0)
    r = minimize(
        cost, best[1], method="Nelder-Mead", options=dict(maxiter=600, xatol=1e-4, fatol=1e-10)
    )
    converged = None
    steps = np.diag([1.0, 0.3, 2.0, 20.0])  # 1 Hz, 0.3 rad, 2 1/s, 20 1/s^2
    for _ in range(restarts):  # fresh simplex of these steps
        sim = r.x + np.vstack([np.zeros(4), steps])
        r2 = minimize(
            cost,
            r.x,
            method="Nelder-Mead",
            options=dict(maxiter=600, xatol=1e-4, fatol=1e-10, initial_simplex=sim),
        )
        converged = bool(r.fun - r2.fun <= 1e-6 * r.fun)
        r = r2 if r2.fun < r.fun else r
        if converged:
            break
    if converged is False:
        import warnings

        warnings.warn(
            f"lcm_fit: the last of {restarts} restarts still lowered the cost by more than 1e-6 of it, "
            "so fit['converged'] is False; pass a larger restarts",
            stacklevel=2,
        )
    if restarts <= 0:  # single run kept as it is; probe it for a lower cost
        lower = min(cost(r.x + s * e) for e in steps for s in (1.0, -1.0, 0.1, -0.1))
        if r.fun - lower > 1e-6 * r.fun:
            import warnings

            converged = False
            warnings.warn(
                f"lcm_fit: the search stopped after {r.nit} iterations (limit 600) at a point that is no "
                f"minimum: one step along a single parameter lowers the cost by {1 - lower / r.fun:.2g} of "
                "it, so fit['converged'] is False and the amplitudes can be far off. Call "
                "lcm_fit(..., restarts=2) and require fit['converged'] to be True",
                stacklevel=2,
            )
    p = r.x
    xx, _, _, M = solve(p)
    nb = len(names)
    fitc = M @ xx[:nb]
    base = S @ xx[nb : nb + S.shape[1]] + 1j * (S @ xx[nb + S.shape[1] :])
    resid = y - fitc - base
    sd = float(np.std(np.r_[resid.real, resid.imag]))
    J = np.vstack([M.real, M.imag])  # crude amplitude SDs (fixed nonlinear parameters)
    try:
        cov = np.linalg.inv(J.T @ J) * sd**2
        crlb = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        crlb = np.full(nb, np.nan)
    return dict(
        amplitudes=dict(zip(names, xx[:nb].tolist())),
        df_hz=float(p[0]),
        phase_rad=float(p[1]),
        lorentz_1_s=float(abs(p[2])),
        gauss_1_s2=float(abs(p[3])),
        fit=fitc,
        baseline=base,
        residual=resid,
        ppm=x,
        data=y,
        residual_sd=sd,
        crlb_like=dict(zip(names, crlb.tolist())),
        basis_protons=dict(zip(names, np.abs(B[:, 0]).tolist())),
        converged=converged,
        cost=float(r.fun),
    )
