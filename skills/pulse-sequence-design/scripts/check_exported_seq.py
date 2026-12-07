#!/usr/bin/env python3
"""Measure what an exported Pulseq file does, independent of the script that built it.

Conventions: SI units (s, m, Hz); k and gradient moments in cycles/m; gradients in mT/m and slew in T/m/s; angles in
degrees. TE = excitation RF centre -> the point where the readout passes closest to k = 0 (interpolated between
samples; the centre of the ADC window when k does not move during the ADC). TR = spacing of excitation centres (per
slice when excitations differ in frequency offset). TI = inversion centre -> next excitation centre. Echo spacing =
time between consecutive echoes of one excitation, an echo being the instant defined for TE. k is pypulseq's
calculate_kspace; kz at an echo and the moments around refocusing pulses are the checker's own integrals of the
exported waveforms.
RF roles: rf.use of the file; without it a pulse below 135 deg excites, a larger one refocuses when it lies between
an excitation and its ADC events and inverts otherwise. Saturation, preparation and other pulses are counted apart.

Usage:
  python check_exported_seq.py sequence.seq --spec spec.json --strict      (the end check of a sequence task)
  python check_exported_seq.py --spec-template > spec.json                 (every key with null and its meaning)
  python check_exported_seq.py sequence.seq --te 0.005 --tr 0.02 --flip 15 --slice-thickness 0.005 --rf-spoil 117 \\
      --min-spoil-cycles 2 --matrix 64 64 --fov 0.2 --line-repeats 1 --max-grad 32 --max-slew 130
A spec key is the long flag name with - written as _; its value is what the flag takes (true for a switch). Flags on
the command line override the file; an unknown key is an error. -h lists every flag.
From Python: rep, checks = measure('sequence.seq', te=..., ...); `--api measure` prints every argument.

Output: one JSON line of measured values (--json: all of them), then one line per item:
  PASS / FAIL        an expectation, or a rule that needs none, against the measured value
  WARN               a number the checker has no limit for, a value within 2 % of a limit, a timing deviation inside
                     the raster band whose tolerance was waived (see Timing), raster times the file does not state
  NOT CHECKED        an expectation that applies to this file and was not given
  VERIFY SEPARATELY  what this checker never measures
and a last line: VERDICT: PASS (it names the expectations waived with --not-required), VERDICT: FAIL, or
INCOMPLETE: <names> while a NOT CHECKED line is open (name it after --not-required to waive it). Exit status: 0 no
FAIL, 1 a FAIL, 2 INCOMPLETE under --strict or a usage error.
An expectation the file has nothing to measure for (--ti without an inversion pulse, a flag without a value) is a
FAIL; --max-gap on a file without a gap measure is the one exception (NOT CHECKED max_gap with the reason).

Rules that need no expectation:
  * Pulseq timing check on the raster times of the file ([DEFINITIONS]: BlockDurationRaster, GradientRasterTime,
    RadiofrequencyRasterTime, AdcRasterTime; one the file does not state is pypulseq's default and is named in a
    WARN); gradients continuous at block and event borders; slice gradient on at each selective RF centre.
  * Excitation phases vary: ADC phase minus the phase of its excitation is the same in every readout
    (--receive-phase-in-recon waives).
  * Refocusing pulses: the spin echo, 2 x refocusing centre - previous echo (or excitation centre), falls on the
    k-centre crossing of the readout that follows (--asymmetric-echo waives).
  * Slice-selective 2-D files: |kz| at the k-centre crossing x slice thickness = cycles across the slice; signal
    factor |sinc(cycles)| of a rectangular slice. WARN below 0.99 (1 % loss), FAIL at one cycle or more (first null:
    a selective pulse without its rephaser leaves time-bandwidth/2 cycles) or below --min-slice-signal.
  * With --matrix and --fov: sample step along every readout <= 1/FOV, and reach >= (N/2 - 1)/FOV on every matrix
    axis, both with the relative tolerance 1/N (half a pixel at the edge of the FOV); a readout within 0.5/FOV of
    k = 0 (--centre-not-sampled waives). Files of parallel lines: samples on the kx grid (i - n//2)/FOV, lines on
    the ky[, kz] grid, every grid line acquired (--n-lines COUNT declares a reduced set).
Printed, and judged only against a limit the caller gives: refocusing flip (--refocus-flip); for a 2-D file that is
not parallel lines (--max-gap, units of 1/FOV) the largest angle between neighbouring spokes x reach, or the largest
radial spacing between neighbouring turns of a spiral, and NOT CHECKED max_gap with the reason where neither can be
measured; spoiled steady state (--t1 with --steady-state-tol); crusher moments (--crusher-range); B1, gradient rms
and PNS (--safety with the limits; WARN within 2 % of a limit).
Timing (TE, TR, TI, TE = TR/2 with TR per slice, echo spacing, spin-echo timing): pass --time-tol, the timing
tolerance of the request; the given value is then the only tolerance. Without it a deviation up to 1 us passes and
one beyond one block raster of the file fails; in between there is no verdict: NOT CHECKED time_tol names the
interval and the microseconds, and the file is INCOMPLETE (--not-required time_tol turns the line into a WARN).
1 us, because a Pulseq file states the delay of every RF, gradient and ADC event in whole microseconds: the step
with which a file places an event. One block raster, because every block lasts a whole number of block rasters: an
interval that is closed with a delay block misses a request that lies off that grid by less than one raster,
whether the delay is rounded up or down. Half a dwell is added for TE, TE = TR/2 and the spin-echo timing when k
does not move during the ADC: the file then does not say where in the window the echo lies. The checker takes the
centre of the window; Pulseq takes each sample at the centre of its dwell interval, so an echo placed on a sample
instead of on the centre of the window is half a dwell away. The name of a timing item states the tolerance that
was applied.
Requires pypulseq >= 1.4 and numpy.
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

import argparse
import hashlib
import json
import sys

import numpy as np
import pypulseq as pp

LARGE_FLIP_DEG = 135.0
ROLES = {"excitation", "inversion", "refocusing"}
# tagged pulses that neither excite nor refocus the measured signal
OTHER_USES = {"saturation", "preparation", "other"}
STATIC_K = 1e-3  # cycles/m: below this change over an ADC, k does not move during it
COVER_MARGIN = 0.05  # in units of 1/fov: samples must lie at least this far beyond each end of a coverage interval
GAP_MARGIN = 0.01  # fractional margin below a maximum gap
RAYS = 180  # rays of the turn-spacing measure, at the angles (j + 0.5) x 2 degrees, j = 0 .. 179
_trapz = getattr(np, "trapezoid", None) or np.trapz  # numpy 1.x has trapz only
# pp.Opts argument: name in the [DEFINITIONS] of a file
RASTERS = {
    "block_duration_raster": "BlockDurationRaster",
    "grad_raster_time": "GradientRasterTime",
    "rf_raster_time": "RadiofrequencyRasterTime",
    "adc_raster_time": "AdcRasterTime",
}


def _raster_times(text):
    """Raster times (s) that the [DEFINITIONS] of a .seq text state, as pp.Opts arguments, and the definition names
    it does not state (or states without a positive number): pypulseq's defaults hold for those."""
    found, inside = {}, False
    for line in text.splitlines():
        tok = line.split()
        if tok and tok[0].startswith("["):
            inside = tok[0] == "[DEFINITIONS]"
            continue
        if inside and len(tok) >= 2 and tok[0] in RASTERS.values():
            try:
                v = float(tok[1])
            except ValueError:
                continue
            if v > 0:
                found[tok[0]] = v
    return {a: found[d] for a, d in RASTERS.items() if d in found}, [
        d for d in RASTERS.values() if d not in found
    ]


class _Default(float):
    """A default that measure() can tell from the same number given by the caller."""


def wrap_deg(x):
    """Angle or array of angles x (deg) wrapped to [-180, 180)."""
    return (np.asarray(x, float) + 180.0) % 360.0 - 180.0


def _area(w, t0, t1):
    """Exact integral of a piecewise-linear waveform (t, g) between t0 and t1 (cycles/m if g in Hz/m)."""
    t, g = w
    if len(t) == 0 or t1 <= t0:
        return 0.0
    tt = np.r_[t0, t[(t > t0) & (t < t1)], t1]
    return float(_trapz(np.interp(tt, t, g, left=0, right=0), tt))


class _Moment:
    """Integral from 0 to any time of a piecewise-linear waveform (t, g): one cumulative sum, then a lookup per call.
    Exact for such a waveform: the trapezoid rule has no error on a linear segment, and inside a segment the integral
    is g_i dt + slope dt^2 / 2. With gradients in Hz/m the integral is k in cycles/m (k as the time integral of the
    gradient: Bernstein MA, King KF, Zhou XJ. Handbook of MRI Pulse Sequences. Elsevier, 2004)."""

    def __init__(self, w):
        self.t, self.g = w
        self.c = (
            np.r_[0.0, np.cumsum(np.diff(self.t) * (self.g[:-1] + self.g[1:]) / 2)]
            if len(self.t) > 1
            else np.zeros(len(self.t))
        )

    def __call__(self, x):
        x = np.asarray(x, float)
        if len(self.t) < 2:
            return np.zeros_like(x)
        i = np.clip(np.searchsorted(self.t, x, side="right") - 1, 0, len(self.t) - 2)
        seg = self.t[i + 1] - self.t[i]
        dt = np.clip(x - self.t[i], 0.0, seg)
        slope = np.where(seg > 0, (self.g[i + 1] - self.g[i]) / np.where(seg > 0, seg, 1.0), 0.0)
        return self.c[i] + self.g[i] * dt + 0.5 * slope * dt * dt


def _zero_tol(g):
    """Largest magnitude that counts as zero in the gradient samples g: 1e-9 of their peak, in the type of g."""
    return 1e-9 * max(np.max(np.abs(g)), 1e-12)


def _zero_times(w):
    """Times where a piecewise-linear waveform (t, g) is zero at a breakpoint or changes sign between two."""
    t, g = w
    if len(t) < 2:
        return np.array([])
    tol = _zero_tol(g)
    i = np.where((g[:-1] * g[1:] < 0) & (np.abs(g[:-1]) > tol) & (np.abs(g[1:]) > tol))[0]
    return np.unique(
        np.r_[t[np.abs(g) <= tol], t[i] + (t[i + 1] - t[i]) * g[i] / (g[i] - g[i + 1])]
    )


def _lobes_next_to(w, zeros, mom, rc, t_lo, t_hi):
    """Moment between a refocusing centre rc and the far end of the nearest separate gradient lobe on each side
    (inside t_lo..t_hi): the crusher next to the pulse plus the half of the slice-select lobe that plays with it."""
    if len(zeros) < 2:
        return 0.0, 0.0
    tol = _zero_tol(w[1])

    def is_lobe(a, b):
        return abs(float(np.interp(0.5 * (a + b), w[0], w[1], left=0, right=0))) > tol

    m = int(np.searchsorted(zeros, rc, side="right")) - 1  # zeros[m] <= rc < zeros[m + 1]
    a0 = zeros[m] if m >= 0 else rc
    b0 = zeros[m + 1] if m + 1 < len(zeros) else rc
    if not (m >= 0 and m + 1 < len(zeros) and is_lobe(a0, b0)):
        a0 = b0 = rc  # no gradient on this axis during the pulse
    # rc behind the last zero: the nearest interval between two zeros is the last one
    a1, j = a0, min(int(np.searchsorted(zeros, a0, side="left")), len(zeros) - 1)
    while j > 0 and zeros[j - 1] >= t_lo - 1e-9:
        if is_lobe(zeros[j - 1], zeros[j]):
            a1 = zeros[j - 1]
            break
        j -= 1
    b2, j = b0, int(np.searchsorted(zeros, b0, side="left"))
    while j + 1 < len(zeros) and zeros[j + 1] <= t_hi + 1e-9:
        if is_lobe(zeros[j], zeros[j + 1]):
            b2 = zeros[j + 1]
            break
        j += 1
    return float(mom(rc) - mom(a1)), float(mom(b2) - mom(rc))


def _sq_integral(w):
    """Exact integral of g^2 dt for a piecewise-linear waveform (t, g)."""
    t, g = w
    if len(t) < 2:
        return 0.0
    dt = np.diff(t)
    g0, g1 = g[:-1], g[1:]
    return float(np.sum(dt * (g0 * g0 + g0 * g1 + g1 * g1) / 3.0))


def pns_ramps(w, rheobase, chronaxie, gamma, grad_raster=1e-5):
    """PNS fraction of a piecewise-linear gradient waveform w = (t s, g Hz/m) under the hyperbolic strength-duration model.
    The waveform is cut into runs of one slope sign (zero-slope samples separate runs), and a run whose gradient moves
    by dG (T/m) within tau (s) gives P = |dG| / (rheobase (tau + chronaxie)), rheobase in T/m/s, chronaxie in s, gamma
    in Hz/T. grad_raster (s): gradient raster time of the file; a segment that changes by less than 1e-9 of the peak
    per raster has zero slope. Returns (max P, worst run)."""
    t, g = w
    if len(t) < 2:
        return 0.0, None
    g = g / gamma
    dt = np.diff(t)
    dg = np.diff(g)
    ok = dt > 1e-12
    t0, dt, dg = t[:-1][ok], dt[ok], dg[ok]
    tol = _zero_tol(g)
    sgn = np.where(np.abs(dg) <= tol * np.maximum(dt / grad_raster, 1), 0, np.sign(dg))
    best, worst = 0.0, None
    i = 0
    while i < len(sgn):
        if sgn[i] == 0:
            i += 1
            continue
        j = i
        tau = 0.0
        dG = 0.0
        while (
            j < len(sgn)
            and sgn[j] == sgn[i]
            and (j == i or abs(t0[j] - (t0[j - 1] + dt[j - 1])) < 1e-9)
        ):
            tau += dt[j]
            dG += dg[j]
            j += 1
        P = abs(dG) / (rheobase * (tau + chronaxie))
        if P > best:
            best, worst = (
                P,
                {"t_begin_s": float(t0[i]), "run_s": float(tau), "dG_mT_m": float(dG * 1e3)},
            )
        i = j
    return float(best), worst


def _rf_weights(rf):
    """Time (s) that each sample of an RF shape stands for: from the midpoint before it to the midpoint after it."""
    rt = np.asarray(rf.t)
    return np.diff(np.r_[0.0, (rt[:-1] + rt[1:]) / 2, float(rf.shape_dur)])


def _slice_gradient(r, rt, wz):
    """Gradient of the waveform wz = (t, g) at the RF samples of the pulse record r, rt (s) after the RF start;
    zeros for an empty waveform."""
    if not len(wz[0]):
        return np.zeros_like(rt)
    return np.interp(r["block_start"] + r["rf"].delay + rt, wz[0], wz[1], left=0, right=0)


def _rf(rf, block_start):
    sig = np.asarray(rf.signal)
    w = _rf_weights(rf)
    use = str(getattr(rf, "use", "") or "").lower()
    use = {
        "e": "excitation",
        "r": "refocusing",
        "i": "inversion",
        "s": "saturation",
        "p": "preparation",
        "o": "other",
    }.get(use, use)
    return dict(
        start=block_start + rf.delay,
        end=block_start + rf.delay + float(rf.shape_dur),
        center=block_start + rf.delay + pp.calc_rf_center(rf)[0],
        flip=float(abs(np.sum(sig * w)) * 360.0),
        phase=float(np.rad2deg(rf.phase_offset)),
        use=use if use in ROLES else None,
        rf=rf,
        block_start=block_start,
        other=use if use in OTHER_USES else None,
        freq=float(getattr(rf, "freq_offset", 0.0) or 0.0),
    )


def small_tip_fwhm(r, wz, extent):
    """Full width at half maximum (m) of the small-tip slice profile of one RF pulse, or None.
    r: the checker's record of the pulse (keys 'rf', 'block_start'); wz = (t, g): slice-axis gradient waveform of the
    file (s, Hz/m); the profile is searched within +/- extent (m) of z = 0. None: no slice gradient during the pulse,
    or the half maximum lies outside the extent."""
    rf = r["rf"]
    rt = np.asarray(rf.t)
    sig = np.asarray(rf.signal)
    w = _rf_weights(rf)
    g = _slice_gradient(r, rt, wz)
    if not np.any(abs(g[abs(sig) > 0.05 * abs(sig).max()]) > 1.0):
        return None  # no slice-select gradient during the RF: non-selective
    z = np.linspace(-extent, extent, 2001)
    resp = abs(np.exp(2j * np.pi * np.outer(z, np.cumsum(g * w))) @ (sig * w))
    mid = np.argmin(abs(z))
    half = resp[mid] / 2
    lo = hi = mid
    while lo > 0 and resp[lo] >= half:
        lo -= 1
    while hi < len(z) - 1 and resp[hi] >= half:
        hi += 1
    return None if lo == 0 or hi == len(z) - 1 else float(z[hi] - z[lo])


def _fwhm_once(r, wz, extent, cache):
    """small_tip_fwhm, computed once per distinct pulse (RF samples, slice gradient under the pulse, extent)."""
    rf = r["rf"]
    rt = np.asarray(rf.t)
    g = _slice_gradient(r, rt, wz)
    key = (
        np.asarray(rf.signal).tobytes(),
        rt.tobytes(),
        float(rf.shape_dur),
        np.round(g / max(float(np.max(np.abs(g))), 1e-12), 6).tobytes(),
        round(float(np.max(np.abs(g))), 3),
        extent,
    )
    if key not in cache:
        cache[key] = small_tip_fwhm(r, wz, extent)
    return cache[key]


def centre_gradient_fraction(r, wz):
    """|slice gradient at the RF centre| / max |slice gradient| while the RF plays (None: no slice gradient).
    r: the checker's record of the pulse; wz = (t, g): slice-axis gradient waveform (s, Hz/m).
    A half pulse that ends, with its centre, where its gradient has ramped to 0 gives about 0."""
    rf = r["rf"]
    rt = np.asarray(rf.t)
    sig = np.asarray(rf.signal)
    if not len(wz[0]):
        return None
    g = _slice_gradient(r, rt, wz)[abs(sig) > 0.05 * abs(sig).max()]
    if not g.size or np.max(abs(g)) <= 1.0:
        return None
    return float(abs(np.interp(r["center"], wz[0], wz[1], left=0, right=0)) / np.max(abs(g)))


def _err_us(measured, requested):
    m, r = np.atleast_1d(np.asarray(measured, float)), np.atleast_1d(np.asarray(requested, float))
    if not len(m) or not len(r):
        return None
    # every measured value near a requested one, and the reverse
    d = np.abs(m[:, None] - r[None, :])
    return float(max(d.min(1).max(), d.min(0).max()) * 1e6)


def gradient_jumps(gblocks, gamma=42.576e6, max_slew=None, grad_raster=1e-5):
    """Count discontinuities of each axis gradient: an arbitrary gradient whose first value is nonzero but starts
    after a delay or after a block ending at another value, or whose last value is nonzero but ends before the block
    end or before a block starting at another value. Trapezoids start and end at 0. Tolerance: 5 % of one raster step at
    the maximum slew (max_slew T/m/s, gamma Hz/T, grad_raster s: the gradient raster time of the file) or 1e-3 of the
    peak. gblocks: list of (block start s, block duration s, [gx, gy, gz] events or None). Returns (jumps per axis, up
    to four examples)."""
    peak = 1.0
    for _, _, gs in gblocks:
        for g in gs:
            if g is not None:
                peak = max(
                    peak,
                    abs(getattr(g, "amplitude", 0.0)),
                    abs(getattr(g, "first", 0.0)),
                    abs(getattr(g, "last", 0.0)),
                )
    tol = 0.05 * max_slew * gamma * grad_raster if max_slew else 1e-3 * peak
    jumps = [0, 0, 0]
    ex = []
    for ax in range(3):
        prev_end = 0.0
        for t0, dur, gs in gblocks:
            g = gs[ax]
            if g is None or g.type == "trap":
                start = end = 0.0
                ends_at_boundary = False
                inner = []
            else:
                first, last = float(g.first), float(g.last)
                gd = float(g.delay)
                gend = gd + float(g.shape_dur)
                start = first if gd < 1e-9 else 0.0
                ends_at_boundary = abs(gend - dur) < 1e-9
                end = last if ends_at_boundary else 0.0
                inner = []
                if gd >= 1e-9 and abs(first) > tol:
                    inner.append(("first value after a delay", first))
                if not ends_at_boundary and abs(last) > tol:
                    inner.append(("last value before the block end", last))
            if abs(start - prev_end) > tol:
                jumps[ax] += 1
                len(ex) < 4 and ex.append(
                    {
                        "axis": "xyz"[ax],
                        "t_s": round(t0, 7),
                        "from_Hz_m": prev_end,
                        "to_Hz_m": start,
                    }
                )
            for what, v in inner:
                jumps[ax] += 1
                len(ex) < 4 and ex.append({"axis": "xyz"[ax], "t_s": round(t0, 7), what: v})
            prev_end = end
        if abs(prev_end) > tol:
            jumps[ax] += 1
    return jumps, ex


def _uniq(x, nd=4):
    return sorted(set(round(float(v), nd) for v in x if np.isfinite(v)))


def _kspace(s):
    """(k at the ADC samples, shape (n, 3), cycles/m; sample times s) from pypulseq."""
    try:
        d = s.calculate_kspace(output_as_dict=True)
        return np.asarray(d["k_traj_adc"]).T, np.asarray(d["t_adc"])
    except TypeError:  # pypulseq without the dict output
        k, _, _, _, ta = s.calculate_kspace()
        return np.asarray(k).T, np.asarray(ta)


def _closest(seg):
    """Where the straight path through consecutive samples (rows of seg) comes closest to the origin: (distance,
    index i, fraction f), the point being seg[i] + f (seg[i+1] - seg[i]); f reaches -0.5 before the first and 1.5 after
    the last sample (the ends of the ADC window). f is None when the path does not move."""
    n = len(seg)
    kn = np.linalg.norm(seg, axis=1)
    j = int(np.argmin(kn))
    if n < 2 or float(np.max(np.ptp(seg, axis=0))) < STATIC_K:
        return float(kn[j]), j, None
    best = (float(kn[j]), j, 0.0)
    for i in (j - 1, j):
        if 0 <= i < n - 1:
            d = seg[i + 1] - seg[i]
            dd = float(d @ d)
            if dd > 0:
                f = float(
                    np.clip(-(seg[i] @ d) / dd, -0.5 if i == 0 else 0.0, 1.5 if i == n - 2 else 1.0)
                )
                dist = float(np.linalg.norm(seg[i] + f * d))
                if dist < best[0]:
                    best = (dist, i, f)
    return best


def _straight(u):
    """Unit direction of a path whose samples (rows of u) lie on one straight line (to 1e-3 of its length), else None."""
    dv = u[-1] - u[0]
    L = float(np.linalg.norm(dv))
    if L <= 0:
        return None
    d = dv / L
    return d if float(np.max(np.abs((u - u[0]) @ np.array([-d[1], d[0]])))) <= 1e-3 * L else None


def _path_key(u):
    """Key of a readout path (rows of u: samples in units of 1/FOV) that is the same for the path played backwards."""
    return min(
        np.round(u[[0, len(u) // 2, -1]], 2).tobytes(),
        np.round(u[[-1, (len(u) - 1) // 2, 0]], 2).tobytes(),
    )


def _ray_reach(d, half):
    """(N/2 - 1)/FOV along the unit direction d: radius of the ellipse with half axes half - 1, units of 1/FOV."""
    return 1.0 / float(np.hypot(d[0] / max(half[0] - 1.0, 1.0), d[1] / max(half[1] - 1.0, 1.0)))


def _spoke_gap(paths, dirs, half):
    """Projection (radial) readouts: largest angle between neighbouring spoke directions x reach, units of 1/FOV.
    paths: (n, 2) sample positions in units of 1/FOV per axis; dirs: their unit directions (_straight); half:
    (nx/2, ny/2). Measured when every line passes within 0.5 of k = 0. A spoke counts for each direction in which
    it reaches (N/2 - 1)/FOV to within 0.5, so a spoke through the centre counts for both. Neighbouring spokes are
    farthest apart at their outer ends: for every pair of neighbouring directions the arc is the angle between them
    x the reach of the pair (the farther of the two ends, at most the matrix edge (N/2)/FOV in that direction); the
    result is the largest arc. With one reach for all spokes this is the largest angle x the reach |k|max.
    Source: angular sampling requirement of projection acquisition, arc between neighbouring spokes at the edge of
    k-space at most 1/FOV, which gives pi/2 x N spokes for spokes of N samples through the centre (Bernstein MA,
    King KF, Zhou XJ. Handbook of MRI Pulse Sequences. Elsevier, 2004). Returns (gap, detail) or (None, reason)."""
    if any(abs(float(u[0] @ np.array([-d[1], d[0]]))) > 0.5 for u, d in zip(paths, dirs)):
        return None, "straight readouts that do not all pass within 0.5/FOV of k = 0"
    ang, ext = [], []
    for u, d in zip(paths, dirs):
        along = u @ d
        need = _ray_reach(d, half) - 0.5
        if along.max() >= need:
            ang.append(np.arctan2(d[1], d[0]))
            ext.append(float(along.max()))
        if along.min() <= -need:
            ang.append(np.arctan2(-d[1], -d[0]))
            ext.append(float(-along.min()))
    if not ang:
        return None, "no spoke reaches (N/2 - 1)/FOV"
    a = np.mod(ang, 2 * np.pi)
    o = np.argsort(a)
    a = a[o]
    e = np.array(ext)[o]
    dth = np.diff(np.r_[a, a[0] + 2 * np.pi])
    mid = a + dth / 2
    edge = 1.0 / np.hypot(np.cos(mid) / half[0], np.sin(mid) / half[1])
    reach = np.minimum(np.maximum(e, np.roll(e, -1)), edge)
    i = int(np.argmax(dth * reach))
    return float(dth[i] * reach[i]), {
        "measure": "largest angle between neighbouring spoke directions x reach",
        "spoke_directions": len(a),
        "angle_deg": round(float(np.rad2deg(dth[i])), 4),
        "reach_units_of_1_over_fov": round(float(reach[i]), 4),
    }


def _radial_spacing(paths, half):
    """Readouts that wind around k = 0 (spirals): largest radial spacing between neighbouring turns, units of 1/FOV.
    paths, half as in _spoke_gap. Measured when every readout passes within 0.5 of k = 0 and moves away from it
    without turning back (spiral out, spiral in, in-out: |k| monotonic to 1e-3 of its largest value). The straight
    segments between consecutive samples are intersected exactly with RAYS rays from k = 0. On each ray the
    crossings inside (N/2 - 1)/FOV are sorted by radius; the spacings are the differences of consecutive crossings
    and the distance from the last one to (N/2 - 1)/FOV; the result is the largest spacing over all rays. No value
    when a ray has fewer than two crossings.
    Source: radial sampling requirement of spiral trajectories: for the Archimedean spiral k = lambda theta
    exp(i theta) with lambda = interleaves / (2 pi FOV), neighbouring turns of all interleaves together are 1/FOV
    apart along every radius (Bernstein MA, King KF, Zhou XJ. Handbook of MRI Pulse Sequences. Elsevier, 2004).
    Returns (spacing, detail) or (None, reason)."""
    for u in paths:
        dist, i0, _ = _closest(u)
        rr = np.linalg.norm(u, axis=1)
        tol = 1e-3 * float(rr.max())
        if dist > 0.5 or any(
            len(x) and float(np.max(np.maximum.accumulate(x) - x)) > tol
            for x in (rr[i0 + 1 :], rr[i0::-1])
        ):
            return (
                None,
                "a readout does not pass within 0.5/FOV of k = 0 or does not move away from it without turning back",
            )
    P = np.concatenate([u[:-1] for u in paths])
    Q = np.concatenate([u[1:] for u in paths])
    worst, at, counts = 0.0, 0.0, []
    for j in range(RAYS):
        phi = (j + 0.5) * 2 * np.pi / RAYS
        d = np.array([np.cos(phi), np.sin(phi)])
        nrm = np.array([-d[1], d[0]])
        a = P @ nrm
        b = Q @ nrm
        hit = (a < 0) != (b < 0)  # the segment crosses the line of the ray
        t = (P[hit] + (a[hit] / (a[hit] - b[hit]))[:, None] * (Q[hit] - P[hit])) @ d
        lim = _ray_reach(d, half)
        t = np.sort(t[(t > 0) & (t < lim)])
        counts.append(len(t))
        if len(t) >= 2:
            gap = float(np.max(np.diff(np.r_[t, lim])))
            if gap > worst:
                worst, at = gap, phi
    if min(counts) < 2:
        return (
            None,
            f"{sum(c < 2 for c in counts)} of {RAYS} rays from k = 0 are crossed fewer than two times inside (N/2 - 1)/FOV: no spacing between turns there",
        )
    return worst, {
        "measure": f"largest radial spacing between neighbouring turns of the readout paths on {RAYS} rays from k = 0",
        "at_ray_angle_deg": round(float(np.rad2deg(at)), 1),
        "crossings_per_ray_min_max": [int(min(counts)), int(max(counts))],
    }


# every name that can appear after NOT CHECKED, and what to give (the name is what --not-required takes)
EXPECTATIONS = {
    "max_grad": "--max-grad MT_PER_M (peak gradient limit)",
    "max_slew": "--max-slew T_PER_M_PER_S (peak slew limit)",
    "te": "--te S [S ...] (one value per echo; with --epi one per excitation)",
    "tr": "--tr S [S ...] (every excitation interval)",
    "ti": "the file has inversion pulses: --ti S [S ...]",
    "time_tol": "a timing differs from the request by more than 1 us and at most one block raster: --time-tol S (the timing tolerance of the request)",
    "flip": "--flip DEG (excitations with an ADC)",
    "slice_thickness": "the file has slice-selective pulses: --slice-thickness M",
    "rf_spoil": "excitation phases vary: --rf-spoil DEG (quadratic increment) or --rf-phase-cycle DEG (linear step)",
    "min_spoil_cycles": "several excitations with unbalanced gradients: --min-spoil-cycles N (spoiler after the last ADC)",
    "min_inversion_spoil_cycles": "the file has inversion pulses: --min-inversion-spoil-cycles N",
    "matrix": "--matrix NX NY [NZ] and --fov F [FY FZ] (step, reach, grid and acquired lines)",
    "n_adc": "--n-adc N or --line-repeats R (acquired ADC count)",
    "echo_spacing": "an excitation has several ADC events: --echo-spacing S, --max-echo-spacing S, or every echo in --te",
    "crusher_range": "the file has refocusing pulses: --crusher-range LOW HIGH (cycles/m)",
    "cpmg": "the file has refocusing pulses: --cpmg, refocusing pulses in quadrature with the excitation (Meiboom-Gill)",
    "refocus_flip": "the file has refocusing pulses: --refocus-flip DEG",
    "min_slice_signal": "slice-selective 2-D file: --min-slice-signal FRACTION (through-slice signal factor at the echo)",
    "max_gap": "readouts are not parallel lines: --max-gap G (units of 1/FOV; spokes: largest angle between neighbours x reach; spirals: "
    "largest radial spacing between neighbouring turns)",
    "steady_state": "periodic spoiled excitation train: --t1 S [S ...] and --steady-state-tol FRACTION",
    "rf_dead_time": "--rf-dead-time S",
    "rf_ringdown_time": "--rf-ringdown-time S",
    "adc_dead_time": "--adc-dead-time S",
}


def measure(
    seq_path,
    te=None,
    tr=None,
    flip=None,
    slice_thickness=None,
    rf_spoil=None,
    max_grad=None,
    max_slew=None,
    gamma=42.576e6,
    ti=None,
    balanced=False,
    rf_phase_cycle=None,
    te_half_tr=False,
    cpmg=False,
    min_spoil_cycles=None,
    min_inversion_spoil_cycles=None,
    matrix=None,
    fov=None,
    monopolar=False,
    balanced_tol=0.05,
    epi=False,
    echo_spacing=None,
    crusher_range=None,
    crusher_axis="z",
    safety=False,
    pns_rheobase=None,
    pns_chronaxie=None,
    b1rms_max=None,
    b1peak_max=None,
    grms_max=None,
    pns_max=None,
    time_tol=1e-6,
    kx_cover=None,
    max_gap=1.0,
    line_repeats=None,
    n_adc=None,
    rf_dead_time=None,
    rf_ringdown_time=None,
    adc_dead_time=None,
    max_echo_spacing=None,
    refocus_flip=None,
    asymmetric_echo=False,
    min_slice_signal=None,
    n_lines=None,
    centre_not_sampled=False,
    t1=None,
    steady_state_tol=None,
    receive_phase_in_recon=False,
    not_required=(),
):
    """Read seq_path (a .seq file) back and return (report, checks).
    report: dict of measured values; report['not_checked'] names the expectations that apply to the file and were not
    given. checks: list of {'item', 'pass', 'detail'}; an entry with 'warn': True is a WARN (its 'pass' is True).
    Event times, the timing band and the continuity tolerance use the raster times of the file: report['raster_times_us']
    (block, gradient, rf, adc); report['raster_times_assumed'] names those the file does not state (pypulseq defaults).
    Conventions (TE, TR, TI, echo spacing, roles, units) are in the module docstring. Expectations, None = not given:
    te, tr, ti, echo_spacing: float or list (s); with epi=True te is per excitation (the k = 0 crossing of its train).
      time_tol (s): the timing tolerance of the request, for these four, te_half_tr and the spin-echo timing; given:
      FAIL beyond it. Left out: 1 us passes, more than one block raster of the file (plus half a dwell for TE and
      spin-echo timing of an ADC without gradient; module docstring) is a FAIL, and in between there is no verdict:
      'time_tol' joins report['not_checked'] and report['timing_within_raster_band'] names each interval with its
      microseconds (not_required=['time_tol'] makes each a WARN). The item name states the tolerance applied.
      max_echo_spacing (s): upper bound instead of equality. te_half_tr: TE = TR/2, TR per slice.
    flip, refocus_flip (deg, 0.25 deg): excitations with an ADC; refocusing pulses. gamma (Hz/T).
    slice_thickness (m): small-tip FWHM of the excitations within 20 %; also the thickness of the through-slice item,
      which otherwise uses the measured FWHM. min_slice_signal: lowest accepted through-slice signal factor (0 waives).
    rf_spoil (deg): second difference of the excitation phases; rf_phase_cycle (deg): first difference; either also
      requires ADC phase = excitation phase. receive_phase_in_recon=True waives the receive-phase items.
    balanced: net area per TR <= balanced_tol (cycles/m) on every axis. cpmg: refocusing pulses in quadrature with
    the excitation. asymmetric_echo=True waives the spin-echo timing item. crusher_range (lo, hi) cycles/m on
      crusher_axis ('x', 'y', 'z'): moment each side of every refocusing pulse (nearest lobes when other lobes share
      the interval).
    min_spoil_cycles: after the last ADC of each excitation, cycles per slice on z (needs slice_thickness) or per
      voxel in plane (needs matrix and fov). min_inversion_spoil_cycles: z cycles per slice after each inversion.
    matrix (nx, ny[, nz]) and fov (m, or (fx, fy[, fz])): sampling items of the module docstring. monopolar: one
      readout polarity. n_lines: number of distinct (ky[, kz]) lines when the grid is not acquired in full.
      line_repeats: acquisitions of every line (or readout path). n_adc: number of ADC events. centre_not_sampled.
    kx_cover (lo, hi) in units of 1/fov: every ADC samples COVER_MARGIN beyond both ends with no kx gap above max_gap
      (less GAP_MARGIN). max_gap given: also the limit, in 1/FOV with the relative tolerance 1/N, for a 2-D file that
      is not parallel lines: spokes, largest angle between neighbours x reach (_spoke_gap); spirals, largest radial
      spacing between neighbouring turns (_radial_spacing). A file with neither measure gets
      report['max_gap_not_measured'] (the reason; a NOT CHECKED line that is not open) and no verdict from max_gap.
    max_grad (mT/m), max_slew (T/m/s). safety: report B1 rms and peak (uT) and gradient rms (mT/m); limits b1rms_max,
      b1peak_max, grms_max; pns_max with pns_rheobase (T/m/s) and pns_chronaxie (s) for the ramp PNS fraction.
    rf_dead_time, rf_ringdown_time, adc_dead_time (s): every RF/ADC keeps them inside its block.
    t1 (s, float or list) and steady_state_tol: spoiled recursion Mz' = 1 - (1 - Mz cos a) exp(-TR/T1) over the
      excitations (periodic trains without inversion, refocusing or balanced gradients); FAIL when an acquired
      excitation deviates from the steady state by more than the fraction.
    not_required: names (keys of EXPECTATIONS) to leave out of report['not_checked']."""
    tol_given = not isinstance(time_tol, _Default)
    gap_given = not isinstance(max_gap, _Default)
    time_tol = float(time_tol)
    max_gap = float(max_gap)
    not_required = [not_required] if isinstance(not_required, str) else list(not_required or ())
    unknown = [n for n in not_required if n not in EXPECTATIONS]
    if unknown:
        raise ValueError(f"not_required: unknown name(s) {unknown}; names: {sorted(EXPECTATIONS)}")
    te = None if te is None else list(np.atleast_1d(te))
    ti = None if ti is None else list(np.atleast_1d(ti))
    tr = None if tr is None else list(np.atleast_1d(tr))
    t1 = None if t1 is None else list(np.atleast_1d(t1))
    with open(str(seq_path), "rb") as fh:
        raw = fh.read()
    stated, assumed = _raster_times(raw.decode("utf-8", "replace"))
    sysm = pp.Opts(**stated)  # the raster times of the file; pypulseq's defaults for the rest
    s = pp.Sequence(sysm)
    s.read(str(seq_path))
    rep = {"seq_sha256": hashlib.sha256(raw).hexdigest()}
    checks = []
    ok, err = s.check_timing()
    rep["timing_ok"] = bool(ok)
    rep["timing_errors"] = [str(e) for e in err][:5]
    raster, grad_raster = float(sysm.block_duration_raster), float(sysm.grad_raster_time)
    rep["raster_times_us"] = {
        k: round(float(getattr(sysm, a)) * 1e6, 6)
        for k, a in zip(("block", "gradient", "rf", "adc"), RASTERS)
    }
    if assumed:
        rep["raster_times_assumed"] = assumed
    t = 0.0
    rfs = []
    adcs = []
    gblocks = []
    dead = []
    for i in s.block_events:
        b = s.get_block(i)
        bd = s.block_durations[i] if hasattr(s, "block_durations") else pp.calc_duration(b)
        gblocks.append((t, bd, [getattr(b, "g" + a, None) for a in "xyz"]))
        if b.rf is not None and (rf_dead_time is not None or rf_ringdown_time is not None):
            if b.rf.delay < (rf_dead_time or 0) - 1e-9:
                dead.append(
                    f"block {i}: RF delay {b.rf.delay * 1e6:.1f} us is shorter than the RF dead time"
                )
            if bd - (b.rf.delay + float(b.rf.shape_dur)) < (rf_ringdown_time or 0) - 1e-9:
                dead.append(
                    f"block {i}: less than the RF ringdown time between the RF end and the block end"
                )
        if b.adc is not None and adc_dead_time is not None:
            if b.adc.delay < adc_dead_time - 1e-9:
                dead.append(
                    f"block {i}: ADC delay {b.adc.delay * 1e6:.1f} us is shorter than the ADC dead time"
                )
            if bd - (b.adc.delay + b.adc.num_samples * b.adc.dwell) < adc_dead_time - 1e-9:
                dead.append(
                    f"block {i}: less than the ADC dead time between the last sample and the block end"
                )
        if b.rf is not None:
            rfs.append(_rf(b.rf, t))
        if b.adc is not None:
            adcs.append(
                dict(
                    start=t + b.adc.delay,
                    adc=b.adc,
                    end=t + b.adc.delay + b.adc.num_samples * b.adc.dwell,
                )
            )
        t += bd
    total = t
    rep["duration_s"] = total
    rep["n_rf"] = len(rfs)
    rep["n_adc"] = len(adcs)
    waves = list(s.waveforms())[:3]
    while len(waves) < 3:
        waves.append((np.array([]), np.array([])))
    waves = [(np.asarray(w[0], float), np.asarray(w[1], float)) for w in waves]
    mom = [_Moment(w) for w in waves]
    rep["peak_grad_mT_m"] = [
        float(np.max(abs(w[1])) / gamma * 1e3) if len(w[1]) else 0.0 for w in waves
    ]
    rep["gradient_jumps_per_axis"], rep["gradient_jump_examples"] = gradient_jumps(
        gblocks, gamma, max_slew, grad_raster
    )
    rep["peak_slew_T_m_s"] = [
        float(np.max(abs(np.diff(w[1]) / np.maximum(np.diff(w[0]), 1e-12))) / gamma)
        if len(w[1]) > 1
        else 0.0
        for w in waves
    ]
    # --- RF roles
    adc_starts = np.array([a["start"] for a in adcs])
    small = [
        q
        for q in rfs
        if not q["other"]
        and (q["use"] or ("excitation" if q["flip"] < LARGE_FLIP_DEG else "")) == "excitation"
    ]
    for r in rfs:
        if r["other"]:
            r["role"] = "other"
            continue
        if r["use"]:
            r["role"] = r["use"]
            continue
        if r["flip"] < LARGE_FLIP_DEG:
            r["role"] = "excitation"
            continue
        nxt = next((q["start"] for q in small if q["start"] > r["center"]), total)
        prev_exc = any(q["center"] < r["center"] for q in small)
        has_adc = bool(np.any((adc_starts > r["end"]) & (adc_starts < nxt)))
        r["role"] = "refocusing" if (prev_exc and has_adc) else "inversion"
    exc = [r for r in rfs if r["role"] == "excitation"]
    inv = [r for r in rfs if r["role"] == "inversion"]
    ref = [r for r in rfs if r["role"] == "refocusing"]
    others = [r for r in rfs if r["role"] == "other"]
    rep["rf_roles"] = {"excitation": len(exc), "inversion": len(inv), "refocusing": len(ref)}
    if others:
        rep["rf_other_pulses"] = {
            u: sum(r["other"] == u for r in others) for u in sorted(set(r["other"] for r in others))
        }
    ec = np.array([r["center"] for r in exc])
    rep["excitation_flip_deg"] = _uniq([r["flip"] for r in exc], 3)
    rep["first_excitation_flips_deg"] = [round(r["flip"], 3) for r in exc[:3]]
    if inv:
        rep["inversion_flip_deg"] = _uniq([r["flip"] for r in inv], 2)
    if ref:
        rep["refocusing_flip_deg"] = _uniq([r["flip"] for r in ref], 2)
    fw_cache = {}
    fw = [_fwhm_once(r, waves[2], 2 * (slice_thickness or 0.01), fw_cache) for r in exc]
    rep["excitation_slice_selective_all"] = bool(exc) and all(f is not None for f in fw)
    rep["excitation_slice_fwhm_mm"] = _uniq([f * 1e3 for f in fw if f is not None], 3)
    cg = [centre_gradient_fraction(r, waves[2]) for r in rfs]
    rep["rf_centre_slice_gradient_fraction_min"] = min(
        [c for c in cg if c is not None], default=None
    )
    # TR: per slice when the excitations of the file differ in frequency offset and each offset repeats
    slices = {}
    for i, r in enumerate(exc):
        slices.setdefault(round(r["freq"], 3), []).append(i)
    multi_slice = len(slices) > 1 and max(len(v) for v in slices.values()) > 1
    groups = list(slices.values()) if multi_slice else [list(range(len(exc)))]
    if multi_slice:
        rep["tr_ms"] = _uniq(np.concatenate([np.diff(ec[g]) for g in groups]) * 1e3, 4)
        rep["slices"] = len(slices)
        rep["slice_spacing_ms"] = _uniq(np.diff(ec) * 1e3, 4)
    else:
        rep["tr_ms"] = _uniq(np.diff(ec) * 1e3, 4)
    # --- ADC timing, TE, receive phase, sampling
    tes = []
    by_owner = {}  # index of the last excitation before an ADC (-1: none) -> its ADC events, in file order
    ref_c = np.array(sorted(r["center"] for r in ref))

    def own_k(axis, p, tq):
        """The checker's own k on one axis at time tq after excitation p: the integral of the gradient from the
        excitation centre, its sign reversed at the centre of each refocusing pulse (a 180 deg pulse turns the
        accumulated phase into its negative, k -> -k: same handbook as _Moment)."""
        k = 0.0
        t0 = ec[p]
        for rc in ref_c[(ref_c > ec[p]) & (ref_c < tq)]:
            k = -(k + float(mom[axis](rc) - mom[axis](t0)))
            t0 = rc
        return k + float(mom[axis](tq) - mom[axis](t0))

    if adcs:
        kk, ta = _kspace(s)
        pos = 0
        for a in adcs:
            n = a["adc"].num_samples
            seg = kk[pos : pos + n]
            tt = ta[pos : pos + n]
            pos += n
            j = int(np.argmin(np.linalg.norm(seg, axis=1)))
            p = int(np.searchsorted(ec, tt[0], side="right") - 1)
            dist, i0, f0 = _closest(seg)
            dw = float(a["adc"].dwell)
            # k-centre crossing
            tc = float(tt[0] - dw / 2 + n * dw / 2) if f0 is None else float(tt[i0] + f0 * dw)
            by_owner.setdefault(p, []).append(a)
            tes.append(tc - ec[p] if p >= 0 else float("nan"))
            a.update(
                k=seg,
                t=tt,
                kmin_index=j,
                kmin=float(np.linalg.norm(seg[j])),
                owner=p,
                tcross=tc,
                kcross=dist,
                static=f0 is None,
                kz_own=own_k(2, p, tc) if p >= 0 else float("nan"),
            )
        echo_gaps = []
        line_gaps = []
        for p, own in sorted(by_owner.items()):
            if p >= 0 and len(own) > 1:
                echo_gaps.extend(np.diff([a["tcross"] for a in own]))
                line_gaps.extend(np.diff([a["t"][0] for a in own]))
        if epi:  # TE per excitation: the k = 0 crossing of the whole train
            tes = []
            for p, own in sorted(by_owner.items()):
                if p < 0:
                    continue
                a0 = own[int(np.argmin([a["kmin"] for a in own]))]
                tes.append(float(a0["tcross"] - ec[p]))
        if echo_gaps:
            rep["echo_spacing_ms"] = _uniq(np.array(echo_gaps) * 1e3, 4)
            rep["line_period_ms"] = _uniq(np.array(line_gaps) * 1e3, 4)
        rep["adc_samples"] = _uniq([a["adc"].num_samples for a in adcs], 0)
        # unacquired (dummy/preparation) excitations
        rep["excitations_before_first_adc"] = int(adcs[0]["owner"])
        rep["excitations_with_adc"] = len(by_owner)
        rep["excitations_without_adc"] = len(exc) - len([p for p in by_owner if p >= 0])
        rep["adc_events_per_excitation"] = _uniq([len(own) for own in by_owner.values()], 0)
        rep["te_ms"] = _uniq(np.array(tes) * 1e3, 4)
        rep["k_center_sample_index"] = _uniq([a["kmin_index"] for a in adcs], 0)
        rep["max_abs_k_at_center_sample_cycles_m"] = max(a["kmin"] for a in adcs)
        rx = np.array(
            [
                wrap_deg(np.rad2deg(a["adc"].phase_offset) - exc[a["owner"]]["phase"])
                if a["owner"] >= 0
                else np.nan
                for a in adcs
            ],
            float,
        )
        okx = np.isfinite(rx)
        rep["adc_minus_excitation_phase_max_deg"] = (
            float(np.max(np.abs(rx[okx]))) if okx.any() else float("nan")
        )
        rep["adc_minus_excitation_phase_spread_deg"] = (
            float(np.max(np.abs(wrap_deg(rx[okx] - rx[okx][0])))) if okx.any() else 0.0
        )
        # spoiler after the last ADC of each excitation interval, to the next RF start
        rf_starts = np.array([r["start"] for r in rfs])
        post = []
        for own in by_owner.values():
            tend = max(-1, *(a["end"] for a in own))
            nxt = rf_starts[rf_starts > tend]
            next_rf = nxt[0] if len(nxt) else total
            post.append([_area(w, tend, next_rf) for w in waves])
        post = np.abs(np.array(post))
        rep["post_readout_spoiler_cycles_m_min_per_axis"] = post.min(0).round(3).tolist()
        if slice_thickness:
            rep["post_readout_z_spoiler_cycles_per_slice_min"] = float(
                post[:, 2].min() * slice_thickness
            )
        if te_half_tr and len(ec) > 1:  # TR as in tr_ms: per slice in a multi-slice file
            half_tr_err = (
                np.array(tes) - np.median(np.concatenate([np.diff(ec[g]) for g in groups])) / 2
            )
            rep["te_minus_half_tr_ms"] = _uniq(half_tr_err * 1e3, 4)
    moving = [a for a in adcs if not a["static"]]
    # --- excitation phase pattern
    ph = np.array([r["phase"] for r in exc])
    if len(ph) >= 2:
        rep["excitation_phase_first_diff_deg"] = _uniq(wrap_deg(np.diff(ph)) % 360, 3)[:8]
    if len(ph) >= 3:
        rep["excitation_phase_second_diff_deg"] = _uniq(wrap_deg(np.diff(ph, 2)) % 360, 3)[:8]
    rep["max_abs_excitation_phase_deg"] = float(np.max(np.abs(ph))) if len(ph) else 0.0
    acquired = sorted(p for p in by_owner if p >= 0)
    phases_vary = (
        len(acquired) > 1 and float(np.max(np.abs(wrap_deg(ph[acquired] - ph[acquired[0]])))) > 0.1
    )
    # --- balanced moments between consecutive excitation centres
    is_balanced = False
    if len(ec) > 1:
        net = np.array([[_area(w, a, b) for w in waves] for a, b in zip(ec[:-1], ec[1:])])
        rep["net_area_per_tr_cycles_m_max_abs"] = np.abs(net).max(0).round(4).tolist()
        rep["net_area_per_tr_cycles_m_spread"] = (net.max(0) - net.min(0)).round(4).tolist()
        is_balanced = max(rep["net_area_per_tr_cycles_m_max_abs"]) <= balanced_tol
    # --- inversion recovery
    if inv:
        tis = []
        inv_sp = []
        for r in inv:
            later_exc = [q for q in exc if q["center"] > r["center"]]
            if later_exc:
                tis.append(later_exc[0]["center"] - r["center"])
                # up to the next excitation START
                inv_sp.append([_area(w, r["end"], later_exc[0]["start"]) for w in waves])
        rep["ti_ms"] = _uniq(np.array(tis) * 1e3, 4)
        if inv_sp:
            sp = np.abs(np.array(inv_sp))
            rep["post_inversion_spoiler_cycles_m_min_per_axis"] = sp.min(0).round(3).tolist()
            if slice_thickness:
                rep["post_inversion_z_spoiler_cycles_per_slice_min"] = float(
                    sp[:, 2].min() * slice_thickness
                )
    # --- spin echo
    if ref:
        tau = []
        rel = []
        for r in ref:
            p = int(np.searchsorted(ec, r["center"], side="right") - 1)
            if p >= 0:
                tau.append(r["center"] - ec[p])
                rel.append(wrap_deg(r["phase"] - exc[p]["phase"]))
        rep["refocusing_after_excitation_ms"] = _uniq(np.array(tau) * 1e3, 4)[:12]
        rep["refocusing_minus_excitation_phase_deg"] = _uniq(rel, 2)
        ax = {"x": 0, "y": 1, "z": 2}[crusher_axis]
        pre, post_ref, near_pre, near_post, late = [], [], [], [], []
        zeros = _zero_times(waves[ax])
        rf_starts_all = np.array(sorted(r["start"] for r in rfs))
        for p, e0 in enumerate(ec):
            nxt = ec[p + 1] if p + 1 < len(ec) else total
            echo = e0
            for r in sorted([r for r in ref if e0 < r["center"] < nxt], key=lambda q: q["center"]):
                e_n = 2 * r["center"] - echo  # ideal echo time after this refocusing pulse
                pre.append(_area(waves[ax], echo, r["center"]))
                post_ref.append(_area(waves[ax], r["center"], e_n))
                a, b = _lobes_next_to(waves[ax], zeros, mom[ax], r["center"], echo, e_n)
                near_pre.append(a)
                near_post.append(b)
                later = rf_starts_all[rf_starts_all > r["center"]]
                t_hi = later[0] if len(later) else total
                # the readout(s) this pulse refocuses
                grp = [adc for adc in adcs if r["center"] < adc["t"][0] < t_hi]
                if grp:
                    late.append(e_n - min(grp, key=lambda adc: adc["kcross"])["tcross"])
                echo = e_n
        if pre:
            pre, post_ref = np.abs(pre), np.abs(post_ref)
            rep["crusher_moment_cycles_m"] = {
                "axis": crusher_axis,
                "before_refocusing": [float(pre.min()), float(pre.max())],
                "after_refocusing": [float(post_ref.min()), float(post_ref.max())],
                "max_relative_mismatch": float(
                    np.max(np.abs(pre - post_ref) / np.maximum(np.maximum(pre, post_ref), 1e-12))
                ),
            }
            near_pre, near_post = np.abs(near_pre), np.abs(near_post)
            scale = max(float(pre.max()), float(post_ref.max()), 1e-12)
            if (
                max(
                    float(np.max(np.abs(near_pre - pre))),
                    float(np.max(np.abs(near_post - post_ref))),
                )
                > 1e-3 * scale
            ):
                rep["crusher_moment_cycles_m"][
                    "nearest_lobes"
                ] = {  # other lobes (diffusion, rephaser) share the interval
                    "before_refocusing": [float(near_pre.min()), float(near_pre.max())],
                    "after_refocusing": [float(near_post.min()), float(near_post.max())],
                }
        if late:
            rep["spin_echo_minus_k_centre_crossing_us"] = [
                round(float(min(late)) * 1e6, 3),
                round(float(max(late)) * 1e6, 3),
            ]
    # --- through-slice dephasing at the k-centre crossing (2-D, slice-selective files)
    mt = None if matrix is None else [int(v) for v in np.atleast_1d(matrix)]
    acq_adcs = [a for a in adcs if a["owner"] >= 0]
    selective = rep["rf_centre_slice_gradient_fraction_min"] is not None
    if acq_adcs and (selective or slice_thickness):
        kzc = np.array([a["kz_own"] for a in acq_adcs])
        th = np.array([slice_thickness or fw[a["owner"]] or np.nan for a in acq_adcs], float)
        ts = {"kz_at_k_centre_cycles_m_max_abs": round(float(np.max(np.abs(kzc))), 4)}
        # 1 % of a cycle across the slice
        q = 0.01 / float(np.nanmin(th)) if np.isfinite(th).any() else 1.0
        lev = np.unique(np.round(kzc / q)) * q
        on_grid = len(lev) >= 3 and float(np.ptp(np.diff(lev))) <= 0.05 * float(
            np.mean(np.diff(lev))
        )
        if (mt is not None and len(mt) > 2) or on_grid:
            ts["not_judged"] = "kz is a partition (or blip) encode: " + (
                "--matrix NX NY NZ"
                if mt is not None and len(mt) > 2
                else f"{len(lev)} equally spaced kz values"
            )
        elif np.isfinite(th).any():
            cyc = float(np.nanmax(np.abs(kzc) * th))
            ts.update(
                cycles_across_slice=round(cyc, 6),
                signal_factor=round(float(abs(np.sinc(cyc))), 6),
                thickness_from="--slice-thickness"
                if slice_thickness
                else "measured FWHM of the excitation",
            )
        rep["through_slice"] = ts
    # --- sampling: step, reach and centre for any trajectory; grid items for files of parallel lines
    parallel = None
    if moving:
        d0 = None
        parallel = True
        for a in moving:
            dv = a["k"][-1] - a["k"][0]
            L = float(np.linalg.norm(dv))
            if L <= 0:
                parallel = False
                break
            dv = dv / L
            off = a["k"] - a["k"][0]
            if float(np.max(np.linalg.norm(off - np.outer(off @ dv, dv), axis=1))) > 1e-3 * L:
                parallel = False
                break
            d0 = dv if d0 is None else d0
            if float(np.linalg.norm(np.cross(d0, dv))) > 1e-3:
                parallel = False
                break
        rep["trajectory"] = "parallel lines" if parallel else "not parallel lines"
    sampling = matrix is not None and fov is not None and bool(adcs)
    if sampling:
        nx = mt[0]
        ny = mt[1] if len(mt) > 1 else mt[0]
        nz = mt[2] if len(mt) > 2 else None
        fv = list(np.atleast_1d(fov))
        fx = fv[0]
        fy = fv[1] if len(fv) > 1 else fv[0]
        fz = fv[2] if len(fv) > 2 else fv[-1]
        D = 3 if nz else 2
        N = np.array([nx, ny, nz or 1], float)[:D]
        F = np.array([fx, fy, fz], float)[:D]
        if moving:
            # sample positions in grid cells (units of 1/FOV)
            us = [a["k"][:, :D] * F for a in moving]
            rep["readout_step_max_units_of_1_over_fov"] = round(
                float(max(np.max(np.linalg.norm(np.diff(u, axis=0), axis=1)) for u in us)), 5
            )
            rep["k_reach_units_of_1_over_fov"] = [
                round(float(max(np.max(np.abs(u[:, i])) for u in us)), 4) for i in range(D)
            ]
            rep["k_centre_closest_approach_units_of_1_over_fov"] = round(
                float(min(_closest(u)[0] for u in us)), 5
            )
            if not parallel:
                cntp = {}
                for u in us:
                    cntp[_path_key(u)] = cntp.get(_path_key(u), 0) + 1
                rep["readout_paths"] = {
                    "readouts": len(us),
                    "distinct": len(cntp),
                    "min": min(cntp.values()),
                    "max": max(cntp.values()),
                }
                if D != 2:
                    gap, gap_detail = None, "3-D file whose readouts are not parallel lines"
                else:
                    dirs = [_straight(u) for u in us]
                    hf = [nx / 2.0, ny / 2.0]
                    gap, gap_detail = (
                        _spoke_gap(us, dirs, hf)
                        if all(direction is not None for direction in dirs)
                        else _radial_spacing(us, hf)
                    )
                if gap is None:
                    rep["max_gap_not_measured"] = gap_detail
                else:
                    rep["largest_gap_between_readout_paths_units_of_1_over_fov"] = round(gap, 3)
                    rep["gap_measure"] = gap_detail
    if sampling and parallel is not False:
        exp_kx = (np.arange(nx) - nx // 2) / fx
        errs = []
        pol = []
        kys = []
        kzs = []
        par = {0: [], 1: []}
        line = {}
        for a in adcs:
            kx = a["k"][:, 0]
            ns = len(kx)
            if ns < nx:
                errs.append(np.inf)
                continue
            pol.append(np.sign(np.median(np.diff(kx))))
            if ns == nx:
                e = float(min(np.max(abs(kx - exp_kx)), np.max(abs(kx[::-1] - exp_kx))))
            else:  # oversampled or extended readout: every grid point is sampled
                e = float(np.max(np.min(abs(kx[None, :] - exp_kx[:, None]), axis=1)))
            errs.append(e)
            j = line.get(a["owner"], 0)
            line[a["owner"]] = j + 1
            par[j % 2].append(e)
            kys.append(float(np.median(a["k"][:, 1])))
            kzs.append(float(np.median(a["k"][:, 2])))
        rep["kx_grid_max_err_cycles_m"] = float(max(errs))
        rep["readout_polarities"] = _uniq(pol, 0)
        rep["readout_samples_vs_nx"] = (
            f"{_uniq([a['adc'].num_samples for a in adcs], 0)} for nx = {nx}"
        )
        rep["kx_grid_max_err_by_line_parity"] = {
            "even": max(par[0]) if par[0] else None,
            "odd": max(par[1]) if par[1] else None,
        }
        rep["ky_lines"] = len(_uniq(kys, 3))
        exp_ky = (np.arange(ny) - ny // 2) / fy
        rep["ky_set_max_err_cycles_m"] = (
            float(max(min(abs(exp_ky - v)) for v in kys)) if kys else None
        )
        rep["ky_order_first_lines"] = [round(v * fy, 3) for v in kys[:6]]
        keys = [(int(np.rint(v * fy)), int(np.rint(w * fz)) if nz else 0) for v, w in zip(kys, kzs)]
        if nz:
            exp_kz = (np.arange(nz) - nz // 2) / fz
            rep["kz_set_max_err_cycles_m"] = (
                float(max(min(abs(exp_kz - w)) for w in kzs)) if kzs else None
            )
        cnt = {}
        for line_key in keys:
            cnt[line_key] = cnt.get(line_key, 0) + 1
        if cnt:
            rep["line_acquisitions"] = {
                "lines": len(cnt),
                "expected_lines": ny * (nz or 1),
                "min": min(cnt.values()),
                "max": max(cnt.values()),
                "lines_acquired_most": [k for k, v in cnt.items() if v == max(cnt.values())][:4],
            }
        grid = [
            (j, l)
            for l in (range(-(nz // 2), nz - nz // 2) if nz else [0])
            for j in range(-(ny // 2), ny - ny // 2)
        ]
        missing = [c for c in grid if c not in cnt]
        rep["grid_lines"] = {
            "acquired": len(grid) - len(missing),
            "of": len(grid),
            "first_missing_ky_kz": missing[:4],
        }
        if kx_cover is not None:
            lo, hi = kx_cover
            cov = []
            bad = 0
            for a in adcs:
                u = np.sort(a["k"][:, 0] * fx)
                inside = u[(u >= lo - 1) & (u <= hi + 1)]
                gaps = np.diff(inside) if len(inside) > 1 else np.array([np.inf])
                m_lo, m_hi = lo - u[0], u[-1] - hi
                g = float(np.max(gaps))
                cov.append((m_lo, m_hi, g))
                bad += not (
                    m_lo >= COVER_MARGIN
                    and m_hi >= COVER_MARGIN
                    and g <= max_gap * (1 - GAP_MARGIN)
                )
            cv = np.array(cov)
            rep["kx_coverage_units_of_1_over_fov"] = {
                "min_margin_below_lo": float(cv[:, 0].min()),
                "min_margin_above_hi": float(cv[:, 1].min()),
                "max_gap": float(cv[:, 2].max()),
                "adc_events_failing": int(bad),
            }
    elif monopolar and moving and parallel:
        rep["readout_polarities"] = _uniq(
            [np.sign(np.median(np.diff(a["k"][:, 0]))) for a in moving], 0
        )
    # --- spoiled steady state: Mz' = 1 - (1 - Mz cos a) exp(-TR/T1), transverse magnetization spoiled before each pulse
    periodic = (
        len(exc) > 2
        and not ref
        and not inv
        and not others
        and not is_balanced
        and not balanced
        and len(rep["tr_ms"]) == 1
        and len(rep["excitation_flip_deg"]) == 1
        and bool(acquired)
    )
    if t1 is not None:
        if periodic:
            alpha = np.deg2rad(exc[0]["flip"])
            trs = rep["tr_ms"][0] * 1e-3
            first, rms, worst = [], [], []
            for T in t1:
                E = float(np.exp(-trs / T))
                sss = (1 - E) / (1 - E * np.cos(alpha))
                dev = []
                for g in groups:  # each slice sees its own excitations only
                    mz = 1.0
                    for i in g:
                        if i in by_owner:
                            dev.append(mz / sss - 1.0)
                        mz = 1 - (1 - mz * np.cos(alpha)) * E
                first.append(round(float(dev[0]), 5))
                rms.append(round(float(np.sqrt(np.mean(np.square(dev)))), 5))
                worst.append(round(float(np.max(np.abs(dev))), 5))
            rep["steady_state"] = {
                "t1_s": [float(T) for T in t1],
                "first_acquired_minus_steady_state_fraction": first,
                "rms_over_acquired_fraction": rms,
                "max_over_acquired_fraction": worst,
            }
        else:
            rep["steady_state"] = (
                "not covered: the recursion holds for periodic spoiled excitation trains (one TR, one flip, no inversion, refocusing or balanced gradients)"
            )
    # --- safety quantities of the whole exported file (nominal RF amplitude)
    if safety or b1rms_max or b1peak_max or grms_max or pns_max:
        e_rf = 0.0
        peak = 0.0
        for r in rfs:
            sig = np.abs(np.asarray(r["rf"].signal)) / gamma
            e_rf += float(np.sum(sig**2 * _rf_weights(r["rf"])))
            peak = max(peak, float(sig.max()))
        rep["b1_rms_whole_file_uT"] = float(np.sqrt(e_rf / total) * 1e6)
        rep["b1_peak_whole_file_uT"] = peak * 1e6
        rep["grad_rms_mT_m"] = [
            float(np.sqrt(_sq_integral(w) / total) / gamma * 1e3) for w in waves
        ]
        if pns_rheobase and pns_chronaxie:
            pn = [pns_ramps(w, pns_rheobase, pns_chronaxie, gamma, grad_raster) for w in waves]
            rep["pns_max_fraction_per_axis"] = [round(v[0], 5) for v in pn]
            rep["pns_worst_run"] = pn[int(np.argmax([v[0] for v in pn]))][1]

    # --- checks
    def chk(name, cond, detail):
        checks.append({"item": name, "pass": bool(cond), "detail": detail})

    def warn(name, detail):
        checks.append({"item": name, "pass": True, "warn": True, "detail": detail})

    def near(value, limit):
        """WARN when a measured value sits within 2 % of a limit: raster rounding can cross it."""
        if limit and value is not None and (abs(value - limit) <= 0.02 * abs(limit)):
            rep.setdefault("margin_warnings", []).append(
                f"{value:.6g} is within 2% of the limit {limit:g}: design inside the limit with a margin"
            )

    # ADC without gradient: echo on the window centre or on a sample
    half_dwell = max([float(a["adc"].dwell) for a in adcs if a.get("static")], default=0.0) / 2
    in_band = []  # timings between 1 us and the band off, no time_tol given

    def timed(what, detail, measured, wanted, band, short, versus="the request"):
        """Timing item `what` under the tolerance rule of the module docstring; its name states the tolerance applied.
        band: the largest deviation (s) that is not a FAIL without time_tol; short, versus: the words of the NOT
        CHECKED line."""
        name = f"{what} within {time_tol * 1e6:g} us"
        if not len(wanted):
            return chk(name, False, dict(detail, error="the expectation has no value"))
        if not len(measured):
            return chk(
                name,
                False,
                dict(detail, error="the file has nothing to measure for this expectation"),
            )
        e_us = detail["max_error_us"]
        inside = e_us <= time_tol * 1e6 + 1e-3
        if tol_given or inside:
            return chk(name, inside, detail)
        why = "one block raster" + (
            " + half a dwell, ADC without gradient" if band > raster else ""
        )
        if e_us > band * 1e6 + 1e-2:  # 0.01 us: float rounding, a request padded by 1 ns
            return chk(f"{what} within {band * 1e6:g} us ({why}; no time_tol given)", False, detail)
        in_band.append(
            f"{short} differs from {versus} by {e_us:.1f} us, within {why} ({band * 1e6:g} us)"
        )
        if "time_tol" in not_required:
            warn(
                f"{what} within {band * 1e6:g} us ({why}; time_tol waived)",
                dict(
                    detail,
                    note=f"differs by {e_us:.1f} us: raster rounding (band {band * 1e6:g} us = {why}); FAIL with --time-tol",
                ),
            )

    chk("pulseq timing", rep["timing_ok"], rep["timing_errors"][:2])
    if assumed:
        warn(
            "raster times that the [DEFINITIONS] of the file do not state: pypulseq defaults assumed",
            {"assumed": assumed, "raster_times_us": rep["raster_times_us"]},
        )
    if rf_dead_time is not None or rf_ringdown_time is not None or adc_dead_time is not None:
        chk(
            "RF and ADC events keep the dead and ringdown times of their blocks",
            not dead,
            {"count": len(dead), "first": dead[:3]},
        )
    if max_grad:
        chk("peak gradient", max(rep["peak_grad_mT_m"]) <= max_grad + 1e-3, rep["peak_grad_mT_m"])
    if max_slew:
        chk("peak slew", max(rep["peak_slew_T_m_s"]) <= max_slew + 1e-3, rep["peak_slew_T_m_s"])
    if te is not None:
        u = np.array(_uniq(np.array(tes), 7))
        timed(
            "realized TE (excitation centre -> k=0 sample)",
            {"te_ms": rep.get("te_ms"), "max_error_us": _err_us(u, te)},
            u,
            te,
            raster + half_dwell,
            "TE",
        )
    if tr is not None:
        u = np.array(rep["tr_ms"]) / 1e3
        timed(
            "realized TR (excitation centres)",
            {
                "tr_ms": rep["tr_ms"],
                "max_error_us": _err_us(u, tr),
                "hint": "several values: pass every interval (e.g. --tr TRAIN_TR CYCLE_GAP)",
            },
            u,
            tr,
            raster,
            "TR",
        )
    if ti is not None:
        u = np.array(rep.get("ti_ms", [])) / 1e3
        timed(
            "realized TI (inversion centre -> excitation centre)",
            {"ti_ms": rep.get("ti_ms"), "max_error_us": _err_us(u, ti)},
            u,
            ti,
            raster,
            "TI",
        )
    if flip is not None:
        judged_exc = acquired if adcs else range(len(exc))
        chk(
            "excitation flip angle (acquired TRs)",
            len(exc) > 0 and np.allclose([exc[p]["flip"] for p in judged_exc], flip, atol=0.25),
            rep["excitation_flip_deg"],
        )
    if refocus_flip is not None:
        chk(
            "refocusing flip angle",
            len(ref) > 0 and np.allclose([r["flip"] for r in ref], refocus_flip, atol=0.25),
            rep.get("refocusing_flip_deg", "no refocusing pulses found"),
        )
    if slice_thickness:
        # the profile is sampled every thickness/500: a width is known to one step
        res = 2 * slice_thickness / 1000
        chk(
            "slice-selective excitation with small-tip FWHM within 20%",
            rep["excitation_slice_selective_all"]
            and all(
                abs(f - slice_thickness) <= 0.2 * slice_thickness + res for f in fw if f is not None
            ),
            rep["excitation_slice_fwhm_mm"],
        )
    if rep["rf_centre_slice_gradient_fraction_min"] is not None:
        chk(
            "selective RF pulses peak under their slice-select gradient (gradient at the RF centre >= 10% of its maximum during the pulse)",
            rep["rf_centre_slice_gradient_fraction_min"] >= 0.1,
            {
                "min_fraction": rep["rf_centre_slice_gradient_fraction_min"],
                "hint": "half pulse: end the RF, with its centre, before the slice gradient ramps down; rewind afterwards",
            },
        )
    ts = rep.get("through_slice")
    if ts and "signal_factor" in ts:
        name = "through-slice dephasing at the k-centre crossing (signal factor of a rectangular slice)"
        det = dict(ts, hint="slice rephaser area, or unequal crushers around a refocusing pulse")
        if min_slice_signal is not None:
            chk(name + f" >= {min_slice_signal:g}", ts["signal_factor"] >= min_slice_signal, det)
        elif ts["cycles_across_slice"] >= 1.0:
            chk(name + ": less than one cycle across the slice", False, det)
        elif ts["signal_factor"] < 0.99:
            warn(name + ": more than 1 % loss; give --min-slice-signal for a verdict", det)
        else:
            chk(name, True, ts)
    elif min_slice_signal is not None:
        chk(
            "through-slice dephasing at the k-centre crossing",
            False,
            (ts or {}).get(
                "not_judged",
                "not measured: no slice-selective excitation with an ADC, or no slice thickness",
            ),
        )

    def phase_err(order, want):
        """Largest deviation (deg) of the order-th difference of the excitation phases from want: in time order, and
        for a multi-slice file also within each slice (a file may count the phase per slice); the smaller is judged."""
        e = float(np.max(np.abs(wrap_deg(np.diff(ph, order) - want))))
        det = {"max_error_deg": e}
        if multi_slice and all(len(g) > order for g in groups):
            det["max_error_deg_within_each_slice"] = float(
                max(np.max(np.abs(wrap_deg(np.diff(ph[g], order) - want))) for g in groups)
            )
            e = min(e, det["max_error_deg_within_each_slice"])
        return e, det

    if rf_spoil is not None:
        if len(ph) >= 3:
            e, det = phase_err(2, rf_spoil)
            chk(
                "quadratic RF spoiling increment",
                e < 0.1,
                dict(det, hint="wrap increment and phase to [0,360) each update"),
            )
        else:
            chk("quadratic RF spoiling increment", False, "needs three excitations or more")
    if rf_phase_cycle is not None:
        if len(ph) >= 2:
            e, det = phase_err(1, rf_phase_cycle)
            chk(
                "RF phase cycling increment",
                e < 0.1,
                rep["excitation_phase_first_diff_deg"]
                if len(det) == 1
                else dict(det, first_diff_deg=rep["excitation_phase_first_diff_deg"]),
            )
        else:
            chk("RF phase cycling increment", False, "needs two excitations or more")
    if adcs and not receive_phase_in_recon:
        if rf_spoil is not None or rf_phase_cycle is not None:
            chk(
                "ADC phase equals the phase of its own excitation",
                rep["adc_minus_excitation_phase_max_deg"] < 0.1,
                rep["adc_minus_excitation_phase_max_deg"],
            )
        elif phases_vary:
            chk(
                "ADC phase follows the phase of its own excitation (same difference in every readout)",
                rep["adc_minus_excitation_phase_spread_deg"] < 0.1,
                {
                    "spread_deg": rep["adc_minus_excitation_phase_spread_deg"],
                    "hint": "set adc.phase_offset = rf.phase_offset in every TR; --receive-phase-in-recon if the reconstruction removes the phase",
                },
            )
    if balanced:
        chk(
            "balanced: zero net gradient area per TR on every axis",
            "net_area_per_tr_cycles_m_max_abs" in rep
            and max(rep["net_area_per_tr_cycles_m_max_abs"]) <= balanced_tol,
            rep.get("net_area_per_tr_cycles_m_max_abs"),
        )
    if te_half_tr:
        if adcs and "te_minus_half_tr_ms" in rep:
            off = half_tr_err[np.isfinite(half_tr_err)]
            timed(
                "TE = TR/2",
                {
                    "te_minus_half_tr_ms": rep["te_minus_half_tr_ms"],
                    "max_error_us": _err_us(off, [0.0]),
                },
                off,
                [0.0],
                raster + half_dwell,
                "TE",
                "TR/2",
            )
        else:
            chk("TE = TR/2", False, "needs ADC events and two excitations or more")
    if cpmg:
        chk(
            "CPMG: refocusing phase = excitation phase +/- 90 deg",
            ref
            and all(abs(abs(x) - 90) < 0.1 for x in rep["refocusing_minus_excitation_phase_deg"]),
            rep.get("refocusing_minus_excitation_phase_deg"),
        )
    if "spin_echo_minus_k_centre_crossing_us" in rep and not asymmetric_echo:
        e_us = max(abs(v) for v in rep["spin_echo_minus_k_centre_crossing_us"])
        timed(
            "spin-echo time (2 x refocusing centre - previous echo) minus k-centre crossing time",
            {
                "spin_echo_minus_k_centre_crossing_us": rep["spin_echo_minus_k_centre_crossing_us"],
                "max_error_us": e_us,
                "hint": "refocusing centre at TE/2, then at ESP/2 before every echo; --asymmetric-echo if the offset is intended",
            },
            [0.0],
            [0.0],
            raster + half_dwell,
            "spin-echo time (2 x refocusing centre - previous echo)",
            "the k-centre crossing",
        )
    if min_spoil_cycles is not None:
        if not adcs:
            chk("post-readout z spoiler (cycles per slice)", False, "no ADC events")
        else:
            z = rep.get("post_readout_z_spoiler_cycles_per_slice_min")
            if z is not None and z >= min_spoil_cycles - 1e-3:
                chk("post-readout z spoiler (cycles per slice)", True, z)
            else:
                cyc = [post[:, 2] * slice_thickness] if slice_thickness else []
                if sampling:
                    cyc += [post[:, 0] * fx / nx, post[:, 1] * fy / ny]
                best = float(np.min(np.max(np.array(cyc), axis=0))) if cyc else None
                if sampling and best >= min_spoil_cycles - 1e-3:
                    chk(
                        "post-readout spoiler on any axis (cycles per slice on z, per voxel in plane)",
                        True,
                        {"min_over_TRs_of_the_largest_axis": best},
                    )
                elif best is None:
                    chk(
                        "post-readout z spoiler (cycles per slice)",
                        False,
                        "needs --slice-thickness (z spoiler) or --matrix and --fov (in-plane spoiler)",
                    )
                else:
                    chk(
                        "post-readout z spoiler (cycles per slice)",
                        False,
                        z
                        if not sampling
                        else {"z_cycles_per_slice": z, "min_over_TRs_of_the_largest_axis": best},
                    )
    if min_inversion_spoil_cycles is not None:
        if slice_thickness:
            chk(
                "post-inversion z spoiler (cycles per slice)",
                inv
                and rep.get("post_inversion_z_spoiler_cycles_per_slice_min", 0)
                >= min_inversion_spoil_cycles - 1e-3,
                rep.get("post_inversion_z_spoiler_cycles_per_slice_min"),
            )
        else:
            chk("post-inversion z spoiler (cycles per slice)", False, "needs --slice-thickness")
    for item, want, upper in (
        ("echo spacing (time between consecutive echoes of one excitation)", echo_spacing, False),
        (
            "echo spacing (time between consecutive echoes of one excitation) <= maximum",
            max_echo_spacing,
            True,
        ),
    ):
        if want is None:
            continue
        es = np.array(rep.get("echo_spacing_ms", [])) / 1e3
        det = {
            "echo_spacing_ms": rep.get("echo_spacing_ms"),
            "line_period_ms": rep.get("line_period_ms"),
        }
        if not len(es):
            chk(item, False, dict(det, error="no excitation with several ADC events"))
        elif upper:
            chk(item, float(es.max()) <= want + 1e-9, det)
            near(float(es.max()), want)
        else:
            timed(
                item + " = requested",
                dict(
                    det,
                    max_error_us=_err_us(es, [want]),
                    hint="an upper bound is --max-echo-spacing",
                ),
                es,
                [want],
                raster,
                "echo spacing",
            )
    if (matrix is None) != (fov is None):
        chk("sampling items", False, "need both --matrix and --fov")
    elif matrix is not None and not adcs:
        chk("sampling items", False, "no ADC events")
    if sampling and moving:
        tolN = 1.0 / float(N.min())
        chk(
            "sample step along every readout <= 1/FOV (relative tolerance 1/N)",
            rep["readout_step_max_units_of_1_over_fov"] <= 1.0 + tolN,
            {
                "max_step_units_of_1_over_fov": rep["readout_step_max_units_of_1_over_fov"],
                "hint": "a larger step folds the object: readout gradient x dwell = 1/FOV",
            },
        )
        need = [float(n) / 2 - 1 for n in N]
        got = rep["k_reach_units_of_1_over_fov"]
        chk(
            "k-space reaches (N/2 - 1)/FOV on every matrix axis",
            all(g >= n - 1e-3 for g, n in zip(got, need)),
            {
                "reach_units_of_1_over_fov": got,
                "needed": need,
                "hint": "an axis far below its value is not encoded (missing phase encoding or partition loop, all readouts on one line)",
            },
        )
        if not centre_not_sampled:
            chk(
                "a readout passes within 0.5/FOV of k = 0",
                rep["k_centre_closest_approach_units_of_1_over_fov"] <= 0.5 + 1e-3,
                rep["k_centre_closest_approach_units_of_1_over_fov"],
            )
    if sampling and parallel is not False:
        chk(
            "Cartesian kx grid (i - n//2)/fov sampled",
            rep["kx_grid_max_err_cycles_m"] <= 0.01,
            {
                "max": rep["kx_grid_max_err_cycles_m"],
                "by_line_parity": rep["kx_grid_max_err_by_line_parity"],
                "samples": rep["readout_samples_vs_nx"],
                "hint": "odd-only error: ADC not centred on reversed flat tops; both: prephaser or k=0 sample index",
            },
        )
        chk(
            "Cartesian ky positions on the grid",
            rep["ky_set_max_err_cycles_m"] is not None and rep["ky_set_max_err_cycles_m"] <= 0.01,
            rep["ky_set_max_err_cycles_m"],
        )
        if "kz_set_max_err_cycles_m" in rep:
            chk(
                "Cartesian kz positions on the grid",
                rep["kz_set_max_err_cycles_m"] is not None
                and rep["kz_set_max_err_cycles_m"] <= 0.01,
                rep["kz_set_max_err_cycles_m"],
            )
        gl = rep["grid_lines"]
        if n_lines is not None:
            chk(
                f"number of distinct (ky[, kz]) grid lines acquired = {n_lines}",
                gl["acquired"] == n_lines,
                gl,
            )
        else:
            chk(
                "every (ky[, kz]) line of the grid acquired",
                gl["acquired"] == gl["of"],
                dict(gl, hint="--n-lines COUNT if the grid is undersampled on purpose"),
            )
        if monopolar:
            chk("monopolar readout", rep["readout_polarities"] == [1.0], rep["readout_polarities"])
        la = rep.get("line_acquisitions")
        if line_repeats is not None:
            chk(
                f"every line acquired exactly {line_repeats} time(s) (an ADC in a dummy repetition adds an acquisition)",
                la is not None
                and la["lines"] == (n_lines if n_lines is not None else la["expected_lines"])
                and la["min"] == la["max"] == line_repeats,
                la,
            )
        elif la and la["min"] != la["max"]:
            rep.setdefault("margin_warnings", []).append(
                f"lines are acquired unequally often {la}: dummies with ADC, navigators or a wrong partition/line loop?"
            )
        if kx_cover is not None:
            kc = rep["kx_coverage_units_of_1_over_fov"]
            chk(
                f"readout coverage of [{kx_cover[0]:g}, {kx_cover[1]:g}]/fov with margin {COVER_MARGIN}/fov beyond each end, gaps <= {max_gap:g}/fov (less {GAP_MARGIN:.0%})",
                kc["adc_events_failing"] == 0,
                dict(
                    kc,
                    hint="samples exactly on an end or spaced exactly at the limit fail after export rounding: "
                    "oversample the readout (2x) and add samples beyond both ends (centered_readout/add_epi_readout oversample=2, extra=1)",
                ),
            )
    elif sampling:  # readouts that are not parallel lines
        rp = rep.get("readout_paths")
        if line_repeats is not None:
            chk(
                f"every readout path acquired exactly {line_repeats} time(s)",
                rp is not None and rp["min"] == rp["max"] == line_repeats,
                rp,
            )
        gap = rep.get("largest_gap_between_readout_paths_units_of_1_over_fov")
        # a file without a sound measure gets a NOT CHECKED line, never a FAIL
        if gap_given and gap is not None:
            chk(
                rep["gap_measure"]["measure"] + f" <= {max_gap:g}/FOV (relative tolerance 1/N)",
                gap <= max_gap * (1 + tolN),
                dict(rep["gap_measure"], gap_units_of_1_over_fov=gap, readout_paths=rp),
            )
            near(gap, max_gap)
        if monopolar:
            chk("monopolar readout", False, "readouts are not parallel lines")
        if kx_cover is not None:
            chk("readout coverage (--kx-cover)", False, "readouts are not parallel lines")
    elif monopolar:
        chk(
            "monopolar readout",
            rep.get("readout_polarities") == [1.0],
            rep.get("readout_polarities", "needs readouts that are parallel lines"),
        )
    if not sampling and matrix is None and fov is None:
        for flag, v in (
            ("--line-repeats", line_repeats),
            ("--n-lines", n_lines),
            ("--kx-cover", kx_cover),
        ):
            if v is not None:
                chk(flag, False, "needs --matrix and --fov")
    if n_adc is not None:
        chk(
            f"number of ADC events = {n_adc}",
            len(adcs) == n_adc,
            {"n_adc": len(adcs), "excitations_with_adc": rep.get("excitations_with_adc")},
        )
    njump = sum(rep["gradient_jumps_per_axis"])
    chk(
        "gradients continuous at block and event boundaries (arbitrary gradients: first/last values match the neighbours)",
        njump == 0,
        {
            "jumps_per_axis_xyz": rep["gradient_jumps_per_axis"],
            "examples": rep["gradient_jump_examples"],
            "hint": "pass first= and last= to make_arbitrary_grad (0 when the neighbouring block has no gradient on that axis)",
        },
    )
    if phases_vary and parallel and fov is not None and "net_area_per_tr_cycles_m_spread" in rep:
        fov_xyz = list(np.atleast_1d(fov))
        fov_xyz = (fov_xyz + [fov_xyz[-1]] * 3)[:3]
        spread = [
            float(v) * float(f)
            for v, f in zip(rep["net_area_per_tr_cycles_m_spread"][:2], fov_xyz[:2])
        ]
        if max(spread) > 0.01:  # export rounding of a rewound lobe stays below 1e-3 cycle
            warn(
                "net gradient moment per TR differs between TRs of an RF-spoiled file (in-plane, cycles across the FOV)",
                {
                    "spread_xy_cycles_across_fov": [round(float(v), 3) for v in spread],
                    "hint": "rewind the phase encode before the next excitation",
                },
            )
    if crusher_range is not None:
        cm = rep.get("crusher_moment_cycles_m")
        lo, hi = crusher_range
        judged = (cm or {}).get("nearest_lobes", cm)
        okc = (
            cm is not None
            and lo <= min(judged["before_refocusing"][0], judged["after_refocusing"][0])
            and max(judged["before_refocusing"][1], judged["after_refocusing"][1]) <= hi
        )
        chk(
            f"spin-echo crusher moments on {crusher_axis} within [{lo:g}, {hi:g}] cycles/m (Pulseq areas: Hz/m * s = 1/m)",
            okc,
            cm if cm else "no refocusing pulses found",
        )
        if cm:
            for v in judged["before_refocusing"] + judged["after_refocusing"]:
                near(v, lo)
                near(v, hi)
    if steady_state_tol is not None:
        ss = rep.get("steady_state")
        if isinstance(ss, dict):
            chk(
                f"spoiled steady state: every acquired excitation within {steady_state_tol:g} of the steady-state signal",
                max(ss["max_over_acquired_fraction"]) <= steady_state_tol,
                dict(
                    ss,
                    excitations_before_first_adc=rep.get("excitations_before_first_adc"),
                    hint="add preparation excitations without ADC",
                ),
            )
        else:
            chk("spoiled steady state", False, ss or "needs --t1")
    if b1rms_max:
        chk(
            "B1+rms over the whole file (uT)",
            rep["b1_rms_whole_file_uT"] <= b1rms_max,
            rep["b1_rms_whole_file_uT"],
        )
        near(rep["b1_rms_whole_file_uT"], b1rms_max)
    if b1peak_max:
        chk(
            "B1 peak (uT)", rep["b1_peak_whole_file_uT"] <= b1peak_max, rep["b1_peak_whole_file_uT"]
        )
        near(rep["b1_peak_whole_file_uT"], b1peak_max)
    if grms_max:
        chk(
            "gradient rms per axis (mT/m)",
            max(rep["grad_rms_mT_m"]) <= grms_max,
            rep["grad_rms_mT_m"],
        )
        near(max(rep["grad_rms_mT_m"]), grms_max)
    if pns_max:
        if "pns_max_fraction_per_axis" in rep:
            chk(
                "ramp PNS fraction",
                max(rep["pns_max_fraction_per_axis"]) <= pns_max,
                rep["pns_max_fraction_per_axis"],
            )
            near(max(rep["pns_max_fraction_per_axis"]), pns_max)
        else:
            chk("ramp PNS fraction", False, "needs --pns-rheobase and --pns-chronaxie")
    if max_grad:
        near(max(rep["peak_grad_mT_m"]), max_grad)
    if max_slew:
        near(max(rep["peak_slew_T_m_s"]), max_slew)
    # --- expectations that apply to this file and were not given
    has_grad = any(len(w[1]) and float(np.max(np.abs(w[1]))) > 0 for w in waves)
    multi_adc = any(len(own) > 1 for p, own in by_owner.items() if p >= 0)
    applies = [
        ("max_grad", has_grad, max_grad is not None),
        ("max_slew", has_grad, max_slew is not None),
        ("te", bool(acq_adcs), te is not None or te_half_tr),
        ("tr", len(rep["tr_ms"]) > 0, tr is not None),
        ("ti", bool(inv), ti is not None),
        ("time_tol", bool(in_band), tol_given),
        ("flip", bool(exc), flip is not None),
        ("slice_thickness", selective, bool(slice_thickness)),
        ("rf_spoil", phases_vary, rf_spoil is not None or rf_phase_cycle is not None),
        (
            "min_spoil_cycles",
            len(acquired) > 1 and not is_balanced and not balanced,
            min_spoil_cycles is not None,
        ),
        ("min_inversion_spoil_cycles", bool(inv), min_inversion_spoil_cycles is not None),
        ("matrix", bool(moving), matrix is not None and fov is not None),
        ("n_adc", bool(adcs), n_adc is not None or line_repeats is not None),
        (
            "echo_spacing",
            multi_adc,
            echo_spacing is not None
            or max_echo_spacing is not None
            or (te is not None and not epi),
        ),
        ("crusher_range", bool(ref), crusher_range is not None),
        ("cpmg", bool(ref), bool(cpmg)),
        ("refocus_flip", bool(ref), refocus_flip is not None),
        ("min_slice_signal", bool(ts) and "signal_factor" in ts, min_slice_signal is not None),
        ("max_gap", parallel is False and "max_gap_not_measured" not in rep, gap_given),
        ("steady_state", periodic, t1 is not None and steady_state_tol is not None),
        ("rf_dead_time", bool(rfs), rf_dead_time is not None),
        ("rf_ringdown_time", bool(rfs), rf_ringdown_time is not None),
        ("adc_dead_time", bool(adcs), adc_dead_time is not None),
    ]
    open_names = [n for n, applicable, given in applies if applicable and not given]
    rep["not_checked"] = [n for n in open_names if n not in not_required]
    rep["waived"] = [n for n in open_names if n in not_required]
    if in_band:
        rep["timing_within_raster_band"] = in_band
    rep["never_checked_here"] = [
        "steady state before the first acquired line (count and convergence of preparation repetitions)",
        "inversion or preparation cycle period and recovery between cycles",
        "that the delivered simulation is KomaMRI output of this exact file (mrfoundry_seqlib.replay_check)",
        "any protocol requirement not listed in the checks above",
    ]
    if isinstance(rep.get("steady_state"), dict) and steady_state_tol is not None:
        rep["never_checked_here"] = rep["never_checked_here"][1:]
    rep["checks"] = checks
    return rep, checks


# same numbers; lets measure() see "not given"
measure.__defaults__ = tuple(
    _Default(d) if n in ("time_tol", "max_gap") else d
    for n, d in zip(
        measure.__code__.co_varnames[1 : measure.__code__.co_argcount], measure.__defaults__
    )
)


def _parser():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    A = ap.add_argument
    A("seq", nargs="?", help="the exported .seq file")
    A("--spec", help="JSON file of expectations: keys are the long flag names with - written as _")
    A(
        "--spec-template",
        action="store_true",
        help="print every spec key with null and its meaning, then exit",
    )
    A(
        "--strict",
        action="store_true",
        help="exit 2 when an expectation that applies to the file was not given (INCOMPLETE)",
    )
    A(
        "--not-required",
        nargs="+",
        default=[],
        metavar="NAME",
        help="names of NOT CHECKED lines to waive",
    )
    A(
        "--te",
        type=float,
        nargs="*",
        help="s; excitation centre -> k-centre crossing, one value per echo (per excitation with --epi)",
    )
    A(
        "--tr",
        type=float,
        nargs="*",
        help="s; every interval between excitation centres (per slice)",
    )
    A("--ti", type=float, nargs="*", help="s; inversion centre -> next excitation centre")
    A(
        "--time-tol",
        type=float,
        help="s; the timing tolerance of the request (TE, TR, TI, TE = TR/2, echo spacing, spin-echo timing). Not given: 1 us (the step of event delays in a Pulseq file) passes, more than one block raster "
        "of the file fails (plus half a dwell for an ADC without gradient), in between there is no verdict (NOT CHECKED time_tol)",
    )
    A("--flip", type=float, help="deg; excitations with an ADC")
    A(
        "--slice-thickness",
        type=float,
        help="m; small-tip FWHM of the excitations within 20 %%, and the thickness of the through-slice item",
    )
    A(
        "--min-slice-signal",
        type=float,
        help="lowest accepted through-slice signal factor at the k-centre crossing, 0 to 1 (0 waives the item)",
    )
    A(
        "--rf-spoil",
        type=float,
        help="deg; quadratic RF spoiling increment (second difference of excitation phases)",
    )
    A(
        "--rf-phase-cycle",
        type=float,
        help="deg; linear phase step between excitations (180 for bSSFP)",
    )
    A(
        "--receive-phase-in-recon",
        action="store_true",
        help="the reconstruction removes the excitation phase: skip the ADC phase items",
    )
    A("--balanced", action="store_true", help="net gradient area per TR is 0 on every axis")
    A("--te-half-tr", action="store_true", help="TE = TR/2 (TR per slice), within --time-tol")
    A(
        "--cpmg",
        action="store_true",
        help="refocusing pulses in quadrature with the excitation (Meiboom-Gill)",
    )
    A("--refocus-flip", type=float, help="deg; flip angle of every refocusing pulse")
    A(
        "--asymmetric-echo",
        action="store_true",
        help="the spin echo is meant to fall away from the k-centre crossing: skip the spin-echo timing item",
    )
    A(
        "--min-spoil-cycles",
        type=float,
        help="spoiler after the last ADC of each excitation: cycles per slice (z) or per voxel (in plane)",
    )
    A(
        "--min-inversion-spoil-cycles",
        type=float,
        help="z spoiler after each inversion pulse, cycles per slice",
    )
    A("--matrix", type=int, nargs="+", help="NX NY [NZ]")
    A("--fov", type=float, nargs="+", help="m; F or FX FY [FZ]")
    A("--monopolar", action="store_true", help="every readout has the same polarity")
    A(
        "--n-lines",
        type=int,
        help="number of distinct (ky[, kz]) grid lines when the grid is undersampled on purpose",
    )
    A(
        "--line-repeats",
        type=int,
        help="times every (ky[, kz]) line or readout path is acquired (1 for a single image)",
    )
    A("--n-adc", type=int, help="number of ADC events")
    A("--centre-not-sampled", action="store_true", help="no readout is meant to pass k = 0")
    A(
        "--kx-cover",
        type=float,
        nargs=2,
        metavar=("LO", "HI"),
        help="kx interval every readout must cover, units of 1/fov, e.g. -N/2 N/2-1",
    )
    A(
        "--max-gap",
        type=float,
        help="units of 1/fov; largest kx gap inside --kx-cover (default 1), and the limit for a 2-D file that is not parallel lines "
        "(spokes: largest angle between neighbours x reach; spirals: largest radial spacing between neighbouring turns)",
    )
    A("--max-grad", type=float, help="mT/m")
    A("--max-slew", type=float, help="T/m/s")
    A(
        "--epi",
        action="store_true",
        help="several lines per excitation: TE to the k = 0 crossing of the train",
    )
    A(
        "--echo-spacing",
        type=float,
        help="s; time between consecutive echoes of one excitation (equality)",
    )
    A("--max-echo-spacing", type=float, help="s; upper bound of the echo spacing")
    A(
        "--crusher-range",
        type=float,
        nargs=2,
        metavar=("LOW", "HIGH"),
        help="cycles/m; crusher moment each side of every refocusing pulse",
    )
    A(
        "--crusher-axis",
        default="z",
        choices=["x", "y", "z"],
        help="axis of the crushers (default z)",
    )
    A("--t1", type=float, nargs="+", help="s; T1 value(s) for the spoiled steady-state recursion")
    A(
        "--steady-state-tol",
        type=float,
        help="largest accepted deviation of an acquired excitation from the steady-state signal, as a fraction",
    )
    A(
        "--safety",
        action="store_true",
        help="report B1 rms and peak (uT) and gradient rms (mT/m) of the whole file",
    )
    A("--pns-rheobase", type=float, help="T/m/s (ramp model P = dG / (rheobase (tau + chronaxie)))")
    A("--pns-chronaxie", type=float, help="s")
    A("--b1rms-max", type=float, help="uT")
    A("--b1peak-max", type=float, help="uT")
    A("--grms-max", type=float, help="mT/m")
    A("--pns-max", type=float, help="fraction of the PNS threshold")
    A("--rf-dead-time", type=float, help="s")
    A("--rf-ringdown-time", type=float, help="s")
    A("--adc-dead-time", type=float, help="s")
    A("--gamma", type=float, default=42.576e6, help="Hz/T (default 42.576e6)")
    A("--json", action="store_true", help="print every measurement in the first line")
    return ap


def main():
    """Command line: see the module docstring."""
    ap = _parser()
    skip = {"help", "seq", "spec", "spec_template"}
    opts = {a.dest: a for a in ap._actions if a.dest not in skip}
    argv = sys.argv[1:]
    if "--spec-template" in argv:
        out = {}
        for k, a in opts.items():
            out[k] = None
            out["_" + k] = (a.help or "").replace("%%", "%")
        print(json.dumps(out, indent=1))
        sys.exit(0)
    pre, _ = ap.parse_known_args(argv)
    from_spec = []
    ns = None
    if pre.spec:
        try:
            spec = json.load(open(pre.spec))
        except (OSError, ValueError) as e:
            ap.error(f"--spec {pre.spec}: {e}")
        if not isinstance(spec, dict):
            ap.error(f"--spec {pre.spec}: a JSON object of key: value is needed")
        spec = {k: v for k, v in spec.items() if not k.startswith("_")}
        bad = sorted(k for k in spec if k not in opts)
        if bad:
            ap.error(f"--spec {pre.spec}: unknown key(s) {bad}; keys: {sorted(opts)}")
        for k, v in spec.items():
            if v is None or v is False:
                continue
            from_spec.append(opts[k].option_strings[0])
            if v is not True:
                from_spec += [str(x) for x in (v if isinstance(v, list) else [v])]
        # the values of the file; the command line below overrides them
        ns = ap.parse_args(from_spec)
    a = ap.parse_args(argv, namespace=ns)
    if not a.seq:
        ap.error("the .seq file is missing")
    bad = [n for n in a.not_required if n not in EXPECTATIONS]
    if bad:
        ap.error(f"--not-required: unknown name(s) {bad}; names: {sorted(EXPECTATIONS)}")
    names = measure.__code__.co_varnames[1 : measure.__code__.co_argcount]
    kw = {
        n: getattr(a, n)
        for n in names
        if hasattr(a, n) and not (n in ("time_tol", "max_gap") and getattr(a, n) is None)
    }
    if a.fov is not None and len(a.fov) == 1:
        kw["fov"] = a.fov[0]
    rep, checks = measure(a.seq, **kw)
    keys = [
        "rf_roles",
        "rf_other_pulses",
        "excitation_flip_deg",
        "refocusing_flip_deg",
        "te_ms",
        "echo_spacing_ms",
        "line_period_ms",
        "tr_ms",
        "slice_spacing_ms",
        "ti_ms",
        "refocusing_after_excitation_ms",
        "excitations_before_first_adc",
        "excitations_with_adc",
        "excitations_without_adc",
        "adc_samples",
        "raster_times_us",
        "raster_times_assumed",
        "trajectory",
        "line_acquisitions",
        "readout_paths",
        "largest_gap_between_readout_paths_units_of_1_over_fov",
        "gap_measure",
        "kx_coverage_units_of_1_over_fov",
        "gradient_jumps_per_axis",
        "excitation_slice_fwhm_mm",
        "through_slice",
        "peak_grad_mT_m",
        "peak_slew_T_m_s",
        "crusher_moment_cycles_m",
        "steady_state",
        "b1_rms_whole_file_uT",
        "b1_peak_whole_file_uT",
        "grad_rms_mT_m",
        "pns_max_fraction_per_axis",
        "seq_sha256",
    ]
    out = rep if a.json else {k: rep[k] for k in keys if k in rep}
    print(json.dumps({k: v for k, v in out.items() if k != "checks"}, default=float))
    for c in checks:
        print(
            ("WARN " if c.get("warn") else "PASS " if c["pass"] else "FAIL ")
            + c["item"]
            + ": "
            + json.dumps(c["detail"], default=float)
        )
    for margin_warning in rep.get("margin_warnings", []):
        print("WARN " + margin_warning)
    for n in rep["not_checked"]:
        if n == "time_tol":
            for x in rep["timing_within_raster_band"]:
                print(
                    f"NOT CHECKED time_tol: {x}: give --time-tol, the timing tolerance of the request"
                )
        else:
            print(f"NOT CHECKED {n}: {EXPECTATIONS[n]}")
    for n in rep["waived"]:
        print(f"NOT CHECKED {n} (waived by --not-required): {EXPECTATIONS[n]}")
    if "max_gap_not_measured" in rep:
        print(
            "NOT CHECKED max_gap: "
            + rep["max_gap_not_measured"]
            + " (no gap measure for this file: --max-gap is not judged and not required)"
        )
    print("VERIFY SEPARATELY: " + "; ".join(rep["never_checked_here"]))
    nfail = sum(not c["pass"] for c in checks)
    nwarn = sum(bool(c.get("warn")) for c in checks) + len(rep.get("margin_warnings", []))
    if nfail:
        print(f"VERDICT: FAIL ({nfail} of {len(checks)} items; {nwarn} WARN)")
    if rep["not_checked"]:
        print(
            "INCOMPLETE: "
            + ", ".join(rep["not_checked"])
            + " (give the expectation, or --not-required "
            + " ".join(rep["not_checked"])
            + ")"
            + (f"; {nfail} item(s) FAIL" if nfail else "")
        )
    elif not nfail:
        print(
            f"VERDICT: PASS ({len(checks)} items; {nwarn} WARN; every expectation that applies to this file was given or waived; waived: "
            + (", ".join(rep["waived"]) or "none")
            + ")"
        )
    sys.exit(1 if nfail else 2 if (a.strict and rep["not_checked"]) else 0)


if __name__ == "__main__":
    main()
