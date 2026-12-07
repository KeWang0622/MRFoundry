"""MRFoundry sequence helpers for PyPulseq + KomaMRI: family builders, timing arithmetic, simulation calls.
Conventions: arguments are SI with the unit in the name (_s, _m, _deg, _rad; _per_m = cycles/m). PyPulseq gradient
amplitudes are Hz/m, areas 1/m. TE = excitation RF centre -> ADC sample at k = 0; TR = spacing of excitation centres;
TI = inversion centre -> excitation centre; echo spacing = time between consecutive echoes. A block lasts as
long as its longest event and starts on the 10 us block raster; RF and ADC delays have a 1 us raster, which is how a
timing is met within 1 us. Simulated samples are sum(rho exp(-2 pi i k.r)) with pypulseq's k.

Commands: build --list | build FAMILY --out file.seq [name=value ...] (writes file.seq and file.spec.json for
check_exported_seq.py --spec) | --sim-status [FOLDER] | --api [NAME ...].
Tested with pypulseq 1.5.0, komamripy 0.0.11-0.0.14 (KomaMRI 0.14, KomaMRICore 0.13), Julia 1.10, numpy 2.x.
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

import ast as _ast
import inspect as _inspect
import json as _json
import os as _os
import sys as _sys
import time as _time
import warnings as _warnings

_STATUS = "koma_status.json"  # written by setup_koma_julia.sh and simulate_with_koma in the folder they run in


def _script_dir():
    """Folder of this file: setup_koma_julia.sh, koma_sim.jl and check_exported_seq.py lie next to it."""
    return _os.path.dirname(_os.path.abspath(__file__))


def _read_status(folder="."):
    try:
        with open(_os.path.join(folder, _STATUS)) as f:
            st = _json.load(f)
        return st if isinstance(st, dict) else None
    except (OSError, ValueError):
        return None


def _alive(pid):
    try:
        _os.kill(int(pid), 0)
        return True
    except PermissionError:
        return True
    except (OSError, ValueError, TypeError):
        return False


def _last_log_line(path):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            n = f.tell()
            f.seek(max(0, n - 4000))
            lines = [l for l in f.read().decode("utf-8", "replace").splitlines() if l.strip()]
        return lines[-1][:300] if lines else ""
    except (OSError, TypeError):
        return ""


def _sim_status(folder="."):
    """State of the KomaMRI install of this workspace from files only (never starts Julia). Returns a dict with stage
    ('ready' | 'installing' | 'failed' | 'not started'), seconds, julia, project, last_log_line, error, komamripy,
    last_run, folder_age_s and text (the lines --sim-status prints)."""
    import importlib.util

    setup_script = _os.path.join(_script_dir(), "setup_koma_julia.sh")
    now = _time.time()
    st = _read_status(folder) or {}
    stage = st.get("stage") or "not started"
    start = st.get("start")
    end = st.get("end")
    d = dict(
        st,
        stage=stage,
        folder=_os.path.abspath(folder),
        last_log_line=_last_log_line(st.get("log")) if st.get("log") else "",
    )
    if stage == "installing" and not _alive(st.get("pid")):
        stage = d["stage"] = "failed"
        d["error"] = f"the installer (pid {st.get('pid')}) is no longer running"
    d["seconds"] = (
        None if start is None else round((end if end and stage != "installing" else now) - start, 1)
    )
    d["komamripy"] = importlib.util.find_spec("komamripy") is not None
    try:
        d["folder_age_s"] = round(
            now - min(_os.stat(_os.path.join(folder, f)).st_ctime for f in _os.listdir(folder)), 1
        )
    except (OSError, ValueError):
        d["folder_age_s"] = None
    ver = st.get("versions") or {}
    if stage == "ready" and st.get("julia"):
        out = [
            f"simulator: ready (KomaMRICore {ver.get('KomaMRICore')}, Julia {ver.get('julia')}; install took {d['seconds']} s)",
            f"  julia   {st.get('julia')}",
            f"  project {st.get('project')}",
            "  call    simulate_with_koma(seq_file, x, y, z, rho, T1, T2, backend='julia')   # run from this folder: the paths are read from "
            + _STATUS,
        ]
    elif stage == "ready":
        out = ["simulator: ready (backend='komamripy' has run here)"]
    elif stage == "installing":
        out = [
            f"simulator: installing since {d['seconds']} s (pid {st.get('pid')} is running; a first install takes 5-15 min)",
            f"  log {st.get('log')}; last line: {d['last_log_line']}",
        ]
    elif stage == "failed":
        out = [
            f"simulator: failed after {d['seconds']} s: {d.get('error')}",
            f"  log {st.get('log')}; last line: {d['last_log_line']}",
            f"  start again: sh {setup_script} > koma.log 2>&1 &",
        ]
    else:
        out = [
            f"simulator: not started in {d['folder']} (no {_STATUS}; run this from the folder where the install was started)",
            f"  start once: sh {setup_script} > koma.log 2>&1 &",
        ]
    out.append(
        "other backend: komamripy is "
        + (
            "importable: simulate_with_koma(..., backend='komamripy') installs its own Julia at the first call (minutes)"
            if d["komamripy"]
            else "not installed (pip install komamripy), so backend='komamripy' is unavailable"
        )
    )
    lr = st.get("last_run")
    if lr:
        out.append(
            f"last simulation: {lr.get('spins')} spins x {lr.get('adc_samples')} ADC samples in {lr.get('seconds')} s ({lr.get('backend')})"
        )
    if d["folder_age_s"] is not None:
        out.append(f"clock: the oldest entry of this folder is {d['folder_age_s']:.0f} s old")
    d["text"] = "\n".join(out)
    return d


# before numpy and pypulseq: answers in well under 2 s
if __name__ == "__main__" and "--sim-status" in _sys.argv:
    _args = [a for a in _sys.argv[_sys.argv.index("--sim-status") + 1 :] if not a.startswith("-")]
    print(_sim_status(_args[0] if _args else ".")["text"])
    _sys.exit(0)

import numpy as np  # noqa: E402
import pypulseq as pp  # noqa: E402


# ---- system and units ----------------------------------------------------------------------------------------------
def make_system(
    max_grad_mT_m=32,
    max_slew_T_m_s=130,
    rf_dead_time=100e-6,
    rf_ringdown_time=20e-6,
    adc_dead_time=10e-6,
    grad_raster=10e-6,
    rf_raster=1e-6,
    adc_raster=1e-7,
    block_raster=10e-6,
):
    """pp.Opts from explicit units.
    max_grad_mT_m (mT/m), max_slew_T_m_s (T/m/s); rf_dead_time, rf_ringdown_time, adc_dead_time, grad_raster, rf_raster,
    adc_raster, block_raster in s. Returns the pypulseq system object that every helper takes as `system`."""
    return pp.Opts(
        max_grad=max_grad_mT_m,
        grad_unit="mT/m",
        max_slew=max_slew_T_m_s,
        slew_unit="T/m/s",
        rf_dead_time=rf_dead_time,
        rf_ringdown_time=rf_ringdown_time,
        adc_dead_time=adc_dead_time,
        grad_raster_time=grad_raster,
        rf_raster_time=rf_raster,
        adc_raster_time=adc_raster,
        block_duration_raster=block_raster,
    )


def mT_m_to_Hz_m(g_mT_m, gamma_Hz_T=42.576e6):
    """Gradient amplitude mT/m -> Hz/m (the PyPulseq unit): g_mT_m * gamma_Hz_T / 1000."""
    return g_mT_m * (gamma_Hz_T / 1e3)


def Hz_m_to_mT_m(g_Hz_m, gamma_Hz_T=42.576e6):
    """Gradient amplitude Hz/m -> mT/m: g_Hz_m / (gamma_Hz_T / 1000)."""
    return g_Hz_m / (gamma_Hz_T / 1e3)


def mT_m_s_to_per_m(moment_mT_m_s, gamma_Hz_T=42.576e6):
    """Gradient moment (mT/m x s) -> area in 1/m (cycles/m, the PyPulseq unit): moment_mT_m_s * gamma_Hz_T / 1000."""
    return moment_mT_m_s * (gamma_Hz_T / 1e3)


def per_m_to_mT_m_s(area_per_m, gamma_Hz_T=42.576e6):
    """Area in 1/m (cycles/m) -> gradient moment in mT/m x s: area_per_m / (gamma_Hz_T / 1000)."""
    return area_per_m / (gamma_Hz_T / 1e3)


def _up(x, raster):
    return float(np.ceil(x / raster - 1e-9) * raster)


def shortest_trapezoid(area_per_m, system):
    """Shortest trapezoid of a given area under the limits of system.
    area_per_m: 1/m (cycles/m), signed. Returns dict(duration_s, amplitude_Hz_m, rise_s, flat_s) on the gradient raster
    (fall = rise): a triangle at the slew limit, or a plateau at the amplitude limit when the triangle would exceed it."""
    a = abs(area_per_m)
    r = system.grad_raster_time
    rise = max(_up(np.sqrt(a / system.max_slew), r), r)
    amp = a / rise
    flat = 0.0
    if amp > system.max_grad:
        eff = _up(a / system.max_grad, r)
        amp = a / eff
        rise = max(_up(amp / system.max_slew, r), r)
        flat = eff - rise
    return dict(
        duration_s=float(2 * rise + flat),
        amplitude_Hz_m=float(np.sign(area_per_m) * amp),
        rise_s=float(rise),
        flat_s=float(flat),
    )


def _read_amp(fov_m, dwell_s, system, oversample=1):
    """Readout amplitude 1/(oversample fov_m dwell_s) in Hz/m; above the amplitude limit of system: ValueError naming the shortest dwell."""
    g = 1.0 / (oversample * fov_m * dwell_s)
    if g > system.max_grad:
        raise ValueError(
            f"readout: dwell_s = {dwell_s * 1e6:g} us over fov_m = {fov_m:g} m needs {Hz_m_to_mT_m(g):.2f} mT/m, above the limit "
            f"{Hz_m_to_mT_m(system.max_grad):.2f} mT/m in use (the family builders use 95 % of the system limits): "
            f"shortest dwell {1e6 / (oversample * fov_m * system.max_grad):.2f} us"
        )
    return g


def shortest_readout(n, fov_m, dwell_s, system, oversample=1):
    """Shortest readout trapezoid with n * oversample ADC samples on its flat top.
    n: samples across fov_m (m); dwell_s: ADC dwell (s). Returns dict(duration_s, amplitude_Hz_m, rise_s, flat_s,
    bandwidth_Hz): amplitude 1/(oversample fov_m dwell_s), flat top rounded up to the gradient raster, ramps at the
    slew limit. Raises ValueError naming the shortest dwell when the amplitude exceeds the limit of system."""
    g = _read_amp(fov_m, dwell_s, system, oversample)
    r = system.grad_raster_time
    rise = max(_up(g / system.max_slew, r), r)
    flat = _up(n * oversample * dwell_s, r)
    return dict(
        duration_s=float(2 * rise + flat),
        amplitude_Hz_m=float(g),
        rise_s=float(rise),
        flat_s=float(flat),
        bandwidth_Hz=1.0 / dwell_s,
    )


# ---- parts: each returns its events and the time of its anchor (RF centre, k = 0 sample) ---------------------------
def slice_fwhm(rf, gz):
    """Small-tip slice width (FWHM, m) of an RF pulse played on the flat top of the trapezoid gz.
    rf, gz: the events of one block, e.g. from slice_selective_excitation. The profile is |sum rf(t) exp(2 pi i z k(t))|
    with k the running area of gz; the width is taken at half the value at z = 0. Excitations up to 90 deg stay within
    a few percent of it; it does not describe a refocusing or inversion pulse. Returns the FWHM in m (float)."""
    t = rf.delay + np.asarray(rf.t, float)
    sig = np.asarray(rf.signal)
    w = np.diff(np.r_[0.0, (t[:-1] + t[1:]) / 2 - rf.delay, float(rf.shape_dur)])
    m = sig * w
    tg = gz.delay + np.cumsum([0.0, gz.rise_time, gz.flat_time, gz.fall_time])
    a = gz.amplitude
    kz = np.interp(
        t, tg, np.cumsum([0.0, a * gz.rise_time / 2, a * gz.flat_time, a * gz.fall_time / 2])
    )
    span = abs(a) * float(rf.shape_dur)
    if span <= 0:
        raise ValueError("slice_fwhm: the slice-select gradient is zero")
    dz = 0.01 / span
    p0 = abs(m.sum())
    edge = []
    for sgn in (1.0, -1.0):
        z0, prev = 0.0, p0
        for start in range(1, 40001, 64):
            z = sgn * dz * np.arange(start, start + 64)
            p = abs(np.exp(2j * np.pi * np.outer(z, kz)) @ m)
            below = np.nonzero(p < p0 / 2)[0]
            if below.size:
                i = below[0]
                pa = prev if i == 0 else p[i - 1]
                za = z0 if i == 0 else z[i - 1]
                edge.append(za + (z[i] - za) * (pa - p0 / 2) / (pa - p[i]))
                break
            z0, prev = z[-1], p[-1]
        else:
            raise ValueError("slice_fwhm: no half-maximum found (not a selective pulse)")
    return float(edge[0] - edge[1])


_phase_warned = False  # one warning per process for an RF phase of more than one turn


def _phase_note(name, value):
    """Warn once per process when an RF phase is more than one turn (degrees passed for radians?); the phase is used as given."""
    # the flag is looked up by name: a script that copies this function needs no other line
    g = globals()
    if g.get("_phase_warned") or abs(value) <= 2 * np.pi + 1e-9:
        return
    g["_phase_warned"] = True
    import warnings

    warnings.warn(
        f"{name} = {value:g} is more than one turn; radians are expected (np.deg2rad({value:g}) = {np.deg2rad(value):.4f}). "
        "An unwrapped phase in radians is fine: this warning is printed once.",
        stacklevel=3,
    )


def slice_selective_excitation(
    system,
    flip_deg,
    slice_thickness_m,
    duration=2e-3,
    tbw=4,
    apodization=0.5,
    center_shift=0.0,
    use="excitation",
    phase_offset=0.0,
    match_fwhm=False,
):
    """Sinc pulse played WITH its slice-select gradient: seq.add_block(rf, gz).
    system: from make_system(); flip_deg; slice_thickness_m (m); duration (s); tbw: time-bandwidth product;
    apodization: 0 none, 0.5 Hamming;
    use: 'excitation' | 'refocusing' | 'inversion' (written to the file); phase_offset in RADIANS, used as given (an
    unwrapped phase is fine; a value above 2 pi warns once per process, in case degrees were passed).
    Returns (rf, gz, rephase_area): play a z trapezoid of rephase_area (1/m) after it; it refocuses from the RF centre.
    Slice width: pypulseq sets the gradient to tbw / (duration x thickness); the small-tip FWHM of that is 0.4 % below
    slice_thickness_m at tbw=4 and 20 % above at tbw=2. match_fwhm=True rescales the gradient once so the FWHM equals
    slice_thickness_m (the builders do); slice_fwhm(rf, gz) measures it.
    center_shift (s, multiple of the RF raster, >= 0) moves the RF later inside the block and lengthens the flat top
    of gz, by the shift rounded up to the gradient raster, to keep the whole pulse on it: use it on an excitation for
    sub-raster timing (TE, TI, TR), since block boundaries sit on the 10 us block raster but the RF delay has the 1 us
    RF raster. The slice gradient then has amplitude x (extension - 2 x shift) more area (1/m) after the RF centre
    than before it. use='excitation': rephase_area accounts for it. use='refocusing': nothing does, the echo keeps
    it as through-slice dephasing, and the call warns with the value in 1/m and in cycles across slice_thickness_m:
    leave a refocusing pulse unshifted and shift the excitation (split_interval) and the ADC (adc_shift of
    centered_readout) instead. use='inversion': no warning, the pulse acts on Mz and the gradient dephases only
    transverse magnetization, which is spoiled after an inversion.
    A short hard (block) pulse is non-selective and is wrong for a 2D slice prescription."""
    _phase_note("phase_offset", phase_offset)
    kw = dict(
        duration=duration,
        apodization=apodization,
        time_bw_product=tbw,
        system=system,
        return_gz=True,
        delay=system.rf_dead_time,
        use=use,
        phase_offset=phase_offset,
    )
    rf, gz, _ = pp.make_sinc_pulse(np.deg2rad(flip_deg), slice_thickness=slice_thickness_m, **kw)
    if match_fwhm:
        rf, gz, _ = pp.make_sinc_pulse(
            np.deg2rad(flip_deg), slice_thickness=slice_thickness_m**2 / slice_fwhm(rf, gz), **kw
        )
    if center_shift:
        r = system.rf_raster_time
        k = round(center_shift / r)
        if abs(k * r - center_shift) > 1e-9 or center_shift < 0:
            raise ValueError("center_shift must be a non-negative multiple of the RF raster")
        ext = np.ceil(center_shift / system.grad_raster_time - 1e-9) * system.grad_raster_time
        gz = pp.make_trapezoid(
            "z",
            amplitude=gz.amplitude,
            flat_time=gz.flat_time + ext,
            rise_time=gz.rise_time,
            fall_time=gz.fall_time,
            delay=gz.delay,
            system=system,
        )
        rf.delay = rf.delay + k * r
        # slice gradient area after the RF centre minus the area before it (1/m)
        more = gz.amplitude * (ext - 2 * k * r)
        if use == "refocusing" and abs(ext - 2 * k * r) > 1e-9:
            _warnings.warn(
                f"slice_selective_excitation(use='refocusing', center_shift={center_shift * 1e6:g} us) leaves the slice gradient unbalanced: "
                f"area after the RF centre minus area before it = {more:.6g} 1/m ({more * slice_thickness_m:.6g} cycles across the "
                f"{slice_thickness_m * 1e3:g} mm slice), which stays on the echo as through-slice dephasing. Leave the refocusing pulse unshifted and "
                "shift the excitation (split_interval) and the ADC (adc_shift of centered_readout) instead.",
                stacklevel=2,
            )
    tc = rf_center_time(rf)
    flat_end = gz.delay + gz.rise_time + gz.flat_time
    return rf, gz, -(gz.amplitude * (flat_end - tc) + 0.5 * gz.amplitude * gz.fall_time)


def hard_pulse(system, flip_deg, duration_s, use, phase_rad=0.0, shift_s=0.0):
    """Non-selective rectangular pulse as one block (inversion, CPMG excitation or refocusing).
    system: from make_system(); flip_deg; duration_s (s); use: 'excitation' | 'refocusing' | 'inversion' (the checker reads
    it from the file); phase_rad: RF phase in radians, used as given (a value above 2 pi warns once per process); shift_s
    (s, multiple of the RF raster) delays the pulse inside its block for sub-raster timing.
    Returns (events, rf_center_s): seq.add_block(*events), the delay in events pads the block to
    the block raster; rf_center_s is the time from the block start to the RF centre."""
    _phase_note("phase_rad", phase_rad)
    fr = system.rf_raster_time
    if shift_s < 0 or abs(shift_s / fr - round(shift_s / fr)) > 1e-6:
        raise ValueError("shift_s must be a non-negative multiple of the RF raster")
    rf = pp.make_block_pulse(
        np.deg2rad(flip_deg),
        duration=duration_s,
        delay=system.rf_dead_time + shift_s,
        phase_offset=phase_rad,
        system=system,
        use=use,
    )
    return [
        rf,
        pp.make_delay(_up(pp.calc_duration(rf), system.block_duration_raster)),
    ], rf_center_time(rf)


def refocusing_blocks(
    system,
    crusher_area_per_m,
    crusher_s,
    slice_thickness_m=None,
    duration_s=2e-3,
    tbw=4,
    phase_rad=np.pi / 2,
    shift_s=0.0,
):
    """180 deg refocusing pulse between two equal z crushers.
    system: from make_system(); crusher_area_per_m: area of each crusher (1/m, e.g. spoiler_area(cycles, slice));
    crusher_s: its duration (s);
    slice_thickness_m: None gives a hard pulse of duration_s, a thickness (m) a sinc of duration_s and tbw with its slice
    gradient; phase_rad: RF phase in radians (excitation phase + pi/2 is the CPMG condition); shift_s (s, hard pulse
    only): delays the RF inside its block. Returns (blocks, rf_center_s, duration_s): add each list of blocks with
    seq.add_block(*b); rf_center_s is measured from the start of the first crusher, duration_s is the total."""
    cr = _trap(system, "z", crusher_area_per_m, crusher_s, "crusher_s")
    if slice_thickness_m is None:
        ev, c = hard_pulse(
            system, 180.0, duration_s, "refocusing", phase_rad=phase_rad, shift_s=shift_s
        )
    else:
        if shift_s:
            raise ValueError(
                "a shifted selective refocusing pulse unbalances its slice gradient: shift the excitation (split_interval) "
                "and the ADC (adc_shift) instead"
            )
        rf, gz, _ = slice_selective_excitation(
            system,
            180.0,
            slice_thickness_m,
            duration=duration_s,
            tbw=tbw,
            use="refocusing",
            phase_offset=phase_rad,
        )
        ev, c = [rf, gz], rf_center_time(rf)
    dc = pp.calc_duration(cr)
    return [[cr], ev, [cr]], dc + c, 2 * dc + pp.calc_duration(*ev)


def centered_readout(
    system, n, fov_m, dwell_s, axis="x", center_index=None, oversample=1, extra=0, adc_shift=0.0
):
    """Readout trapezoid + ADC + prephaser area for a Cartesian line. Returns (read, adc, pre_area).
    system: from make_system(); n: samples across fov_m (m); dwell_s: ADC dwell (s, on the ADC raster); axis: 'x' | 'y' | 'z'.
    The ADC has N = oversample*n + 2*extra samples; sample i sits at k = (i - c) / (oversample*fov) with
    c = extra + oversample*(n//2) (or center_index), so k = 0 is sample c, at adc_sample_time(adc, c) after the block
    start. Play a prephaser of area pre_area (1/m) on the same axis before the readout block.
    Choose by the sampling requirement:
      * each sample index has a required k position: oversample=1, extra=0 (the default).
      * an interval of k must be covered with a bounded spacing between samples: oversample=2, extra>=1, so samples
        lie beyond both ends and the spacing is below the bound. Exactly n samples put the end samples ON the interval
        ends with spacing exactly at the bound; .seq files store gradient amplitudes with 6 significant digits, so
        such designs fail coverage checks about half the time.
    adc_shift (s, multiple of the RF raster, on which Pulseq checks ADC delays) delays the ADC inside the flat top and
    moves the prephaser so sample c stays at k = 0: it moves the k = 0 sample by sub-raster amounts (exact TE).
    A dwell_s that needs more than the amplitude limit raises ValueError naming the shortest dwell."""
    if (
        abs(adc_shift / system.rf_raster_time - round(adc_shift / system.rf_raster_time)) > 1e-6
        or adc_shift < 0
    ):
        raise ValueError(
            "adc_shift must be a non-negative multiple of the RF raster (Pulseq checks ADC delays on it)"
        )
    N = oversample * n + 2 * extra
    c = (extra + oversample * (n // 2)) if center_index is None else center_index
    g = _read_amp(fov_m, dwell_s, system, oversample)  # Hz/m: sample spacing 1/(oversample*fov)
    rast = system.grad_raster_time
    flat = np.ceil((N * dwell_s + adc_shift) / rast - 1e-9) * rast
    read = pp.make_trapezoid(axis, amplitude=g, flat_time=flat, system=system)
    adc = pp.make_adc(
        N, dwell=dwell_s, delay=read.delay + read.rise_time + adc_shift, system=system
    )
    pre_area = -0.5 * g * read.rise_time - g * (adc_shift + (c + 0.5) * dwell_s)
    return read, adc, pre_area


def radial_spoke(
    system, n, fov_m, dwell_s, angle_rad, prephaser_s, adc_shift=0.0, oversample=1, extra=0
):
    """One radial spoke through k = 0: centered_readout and its prephaser rotated in the xy plane.
    system, n, fov_m, dwell_s, adc_shift, oversample, extra: as in centered_readout; angle_rad: direction of the readout
    measured from +kx towards +ky; prephaser_s: prephaser duration (s). Returns (prephaser_events, readout_events,
    k0_s): add each list as one block (other axes may join); k0_s is the time from the readout block start to the
    k = 0 sample."""
    read, adc, pre = centered_readout(
        system, n, fov_m, dwell_s, oversample=oversample, extra=extra, adc_shift=adc_shift
    )
    gp = _trap(system, "x", pre, prephaser_s, "prephaser_s")
    return (
        pp.rotate(gp, angle=angle_rad, axis="z"),
        pp.rotate(read, adc, angle=angle_rad, axis="z"),
        adc_sample_time(adc, extra + oversample * (n // 2)),
    )


def phase_encoding(system, line, n_lines, fov_m, duration_s, axis="y", rewinder_s=None):
    """Phase-encoding trapezoid of one line and its rewinder.
    line: index 0..n_lines-1, encoded at k = (line - n_lines//2) / fov_m (1/m); None (a dummy cycle) gives zero area with
    the same timing. duration_s, rewinder_s (default duration_s): durations (s); axis: 'x' | 'y' | 'z'; system: from
    make_system().
    Returns (g_encode, g_rewind) with opposite areas."""
    k = 0.0 if line is None else (line - n_lines // 2) / fov_m
    return (
        _trap(system, axis, k, duration_s, "phase encoding duration_s"),
        _trap(
            system,
            axis,
            -k,
            duration_s if rewinder_s is None else rewinder_s,
            "phase encoding rewinder_s",
        ),
    )


def line_loop(n_lines, dummies=0):
    """Loop order with dummy cycles: [None] * dummies + [0, ..., n_lines - 1].
    Returns that list. None marks a preparation cycle: play every event except the ADC (an ADC there counts as an
    acquired line)."""
    return [None] * int(dummies) + list(range(int(n_lines)))


def dummy_count(flip_deg, tr_s, t1_s, fraction):
    """Number of preparation excitations of a spoiled gradient echo before Mz is within fraction of its steady state.
    flip_deg; tr_s, t1_s (s); fraction: allowed relative deviation of the longitudinal magnetization before a pulse
    from its steady-state value (caller's choice, e.g. 0.01). Starting from equilibrium with perfect spoiling,
    Mz(n) = Mss + (1 - Mss) q^n with q = E1 cos(flip), E1 = exp(-TR/T1), Mss = (1 - E1)/(1 - q), so
    n = ceil(ln(fraction Mss / (1 - Mss)) / ln|q|) (Bernstein, King, Zhou: Handbook of MRI Pulse Sequences, 2004,
    spoiled gradient echo). Returns an int >= 0. Not valid for balanced SSFP or spin-echo trains: simulate those."""
    e1 = np.exp(-tr_s / t1_s)
    q = abs(e1 * np.cos(np.deg2rad(flip_deg)))
    mss = (1 - e1) / (1 - e1 * np.cos(np.deg2rad(flip_deg)))
    if q <= 0 or (1 - mss) <= fraction * mss:
        return 0
    return int(np.ceil(np.log(fraction * mss / (1 - mss)) / np.log(q) - 1e-9))


def add_epi_readout(
    seq,
    system,
    nx,
    ny,
    fov_m,
    dwell_s,
    extra_blocks=(),
    read_axis="x",
    blip_axis="y",
    fov_y=None,
    oversample=1,
    extra=0,
    echo_interval_s=None,
):
    """Single-shot EPI train with equal echo intervals, appended to seq.
    One prephaser block (plus any extra_blocks events, e.g. the slice rephaser), then ny lines of alternating
    polarity on read_axis with blips on blip_axis during the ramp-down; ADC on the flat top only. seq: the pp.Sequence;
    system: from make_system(); nx, ny: matrix;
    fov_m, fov_y (default fov_m): fields of view (m); dwell_s (s).
    Each line has N = oversample*nx + 2*extra samples; on even lines sample s sits at kx = (s - c)/(oversample*fov)
    with c = extra + oversample*(nx//2), on odd lines the same grid is traversed backwards (k = 0 at sample N-1-c);
    line j sits at ky = (j - ny//2)/fov_y. Required k position per sample -> oversample=1, extra=0; interval coverage
    with a spacing bound -> oversample=2, extra>=1 (with extra > 0, extra is raised until N*dwell_s is on the gradient
    raster; the value used is returned).
    Echo timing: the k = 0 sample of every line lies at the centre of its lobe, so consecutive echoes are exactly one
    line period apart; the ADC of the two polarities starts at different delays (one dwell apart for even nx). This
    needs (c + 0.5)*dwell_s to be a whole number of microseconds (the unit of ADC delays), e.g. a dwell that is an even
    number of us: other dwells raise ValueError. echo_interval_s (s, multiple of the gradient raster) lengthens the
    flat top to that line period; None gives the shortest; a shorter request raises with the shortfall in us.
    Returns dict: line_period = echo_spacing (s), prephaser_duration, n_samples, extra, k0_index_even/odd, read,
    adc (even lines), adc_odd, and t_k0 = time from the start of the prephaser block to the sample at kx = ky = 0
    (TE = excitation centre -> that sample)."""
    fov_y = fov_m if fov_y is None else fov_y
    r = system.grad_raster_time
    fr = system.rf_raster_time

    def on_raster(samples):
        return abs(samples * dwell_s / r - round(samples * dwell_s / r)) < 1e-6

    e0 = extra
    while extra and not on_raster(oversample * nx + 2 * extra) and extra < 64:
        extra += 1  # with extra > 0, pad until N*dwell is on the raster
    if not on_raster(oversample * nx + 2 * extra):
        extra = e0  # no such count: keep the request (the flat top is padded anyway)
    N = oversample * nx + 2 * extra
    c = extra + oversample * (nx // 2)
    # ADC extent on both sides of the k = 0 sample
    before, after = (c + 0.5) * dwell_s, (N - c - 0.5) * dwell_s
    if any(abs(v / fr - round(v / fr)) > 1e-6 for v in (before, after)):
        raise ValueError(
            f"EPI: with dwell {dwell_s * 1e6:g} us the k = 0 sample lies {before * 1e6:g} us after the ADC start, not a whole number "
            f"of microseconds (the unit of ADC delays), so the echoes of the two readout polarities cannot be equally spaced on "
            f"one k grid: use a dwell that is an even number of us (e.g. {2 * max(round(dwell_s / 2e-6), 1):g} us)"
        )
    blip = pp.make_trapezoid(blip_axis, area=1.0 / fov_y, system=system)
    ramp = max(np.ceil(pp.calc_duration(blip) / r - 1e-9) * r, 0)
    g = _read_amp(fov_m, dwell_s, system, oversample)
    # room for the ADC of both polarities around the lobe centre
    flat = np.ceil(2 * max(before, after) / r - 1e-9) * r
    ramp = max(
        ramp, pp.make_trapezoid(read_axis, amplitude=g, flat_time=flat, system=system).rise_time
    )
    shortest = 2 * ramp + flat
    if echo_interval_s is not None:
        period = round(echo_interval_s / r) * r
        if abs(period - echo_interval_s) > fr / 2 + 1e-12:
            raise ValueError(
                f"EPI echo spacing: {echo_interval_s * 1e3:.4f} ms is {abs(period - echo_interval_s) * 1e6:.1f} us off the "
                f"{r * 1e6:g} us gradient raster: nearest {period * 1e3:.2f} ms"
            )
        if period < shortest - 1e-9:
            raise ValueError(
                f"EPI echo spacing: requested {echo_interval_s * 1e3:.4f} ms, shortest feasible {shortest * 1e3:.4f} ms with "
                f"dwell {dwell_s * 1e6:g} us x {N} samples: short by {(shortest - period) * 1e6:.1f} us"
            )
        flat = period - 2 * ramp
    read = pp.make_trapezoid(
        read_axis, amplitude=g, flat_time=flat, rise_time=ramp, fall_time=ramp, system=system
    )
    period = pp.calc_duration(read)
    mid = period / 2
    adc = pp.make_adc(N, dwell=dwell_s, delay=mid - before, system=system)
    adc_odd = pp.make_adc(N, dwell=dwell_s, delay=mid - after, system=system)
    # k = 0 at the centre of every lobe
    gx_pre = pp.make_trapezoid(read_axis, area=-0.5 * read.area, system=system)
    gy_pre = pp.make_trapezoid(blip_axis, area=-(ny // 2) / fov_y, system=system)
    pre_events = [gx_pre, gy_pre] + list(extra_blocks)
    seq.add_block(*pre_events)
    t_pre = pp.calc_duration(*pre_events)
    blip.delay = read.rise_time + read.flat_time
    neg = pp.scale_grad(read, -1)
    for j in range(ny):
        ev = [read, adc] if j % 2 == 0 else [neg, adc_odd]
        seq.add_block(*(ev + ([blip] if j < ny - 1 else [])))
    return dict(
        line_period=period,
        echo_spacing=period,
        prephaser_duration=t_pre,
        t_k0=t_pre + (ny // 2) * period + mid,
        read=read,
        adc=adc,
        adc_odd=adc_odd,
        n_samples=N,
        extra=extra,
        k0_index_even=c,
        k0_index_odd=N - 1 - c,
    )


def rf_center_time(rf):
    """Returns the time (s) from the start of the block containing rf to the RF centre."""
    return rf.delay + pp.calc_rf_center(rf)[0]


def adc_sample_time(adc, index):
    """Returns the time (s) from the start of the block of the ADC event adc to the centre of sample index:
    delay + (index + 0.5) x dwell."""
    return adc.delay + (index + 0.5) * adc.dwell


class RFSpoiler:
    """Quadratic RF spoiling: RFSpoiler(increment_deg).next() returns the phase (rad) for this TR.
    Set it on the RF AND on its ADCs. Increment and phase are wrapped to [0, 360) deg every update so the exported
    text keeps full precision."""

    def __init__(self, increment_deg=117.0):
        self.step, self.inc, self.phase = increment_deg, 0.0, 0.0

    def next(self):
        p = self.phase
        self.inc = (self.inc + self.step) % 360.0
        self.phase = (self.phase + self.inc) % 360.0
        return np.deg2rad(p)


def spoiler_area(cycles, length_m):
    """Returns the gradient area (1/m) that gives cycles of phase across length_m (m; voxel or slice): cycles / length_m."""
    return cycles / length_m


# ---- timing --------------------------------------------------------------------------------------------------------
def fill_delay(target_s, elapsed_s, raster=1e-5, what="interval"):
    """Delay (s) that makes an interval equal target_s on the block raster, for a block that holds ONLY the delay.
    elapsed_s: what the blocks already take (s); raster (s); what: name used in the error. Raises ValueError with the
    shortfall instead of returning the minimum achievable interval. Rounds to the raster: up to 5 us off (use
    reach_interval). A spoiler in the same block needs fill_block."""
    d = round((target_s - elapsed_s) / raster) * raster
    if d < -1e-12:
        raise ValueError(
            f"{what}: requested {target_s * 1e3:.3f} ms but blocks already take {elapsed_s * 1e3:.3f} ms "
            f"(short by {(elapsed_s - target_s) * 1e6:.1f} us)"
        )
    return max(d, 0.0)


def fill_block(target_s, elapsed_s, *events, raster=1e-5, what="interval"):
    """A block lasts as long as its longest event: close an interval with events (spoiler, rewinder) AND its delay.
    target_s: the interval (s); elapsed_s: what the blocks before this one take (s); events: pypulseq events played in
    the closing block; raster: block raster (s); what: name used in the error. Returns the list for
    seq.add_block(*result): the events plus the delay that makes elapsed_s + this block = target_s (an empty list
    when nothing is left to add). Raises ValueError naming the shortest feasible interval when the events alone are
    longer than the time left (fill_delay cannot see them and the interval would silently grow)."""
    room = round((target_s - elapsed_s) / raster) * raster
    need = _up(pp.calc_duration(*events), raster) if events else 0.0
    if room < need - 1e-9:
        raise ValueError(
            f"{what}: requested {target_s * 1e3:.3f} ms, but the blocks before take {elapsed_s * 1e3:.3f} ms and the events of the "
            f"closing block {need * 1e3:.3f} ms: shortest feasible {(elapsed_s + need) * 1e3:.3f} ms (short by {(need - room) * 1e6:.1f} us)"
        )
    return list(events) + ([pp.make_delay(room)] if room > 1e-9 else [])


def reach_interval(target_s, fixed_s, system, what="interval"):
    """Delay and sub-raster shift that make an interval equal target_s within half the RF raster (0.5 us).
    fixed_s: the interval (s) that the blocks give without delay and shift; system: from make_system() (its block and
    RF rasters). Returns (delay_s, shift_s): add a delay
    block of delay_s (a multiple of the block raster) and build the event that ENDS the interval shift_s later inside
    its block (centered_readout adc_shift, slice_selective_excitation center_shift, hard_pulse shift_s);
    0 <= shift_s < block raster, on the RF raster. Raises ValueError with the shortfall in us when target_s < fixed_s;
    what names the interval in the error. split_interval is the variant that shifts the excitation which STARTS it."""
    fr = system.rf_raster_time
    per = int(round(system.block_duration_raster / fr))
    wanted = target_s - fixed_s
    if wanted < -fr / 2 - 1e-12:
        raise ValueError(
            f"{what}: requested {target_s * 1e3:.4f} ms, the blocks need at least {fixed_s * 1e3:.4f} ms: short by {-wanted * 1e6:.1f} us"
        )
    q = max(int(round(wanted / fr)), 0)
    return float((q // per) * system.block_duration_raster), float((q % per) * fr)


def split_interval(interval_s, fixed_s, system):
    """Delay and RF shift that make an RF-centre -> event interval (TE, TI, ESP/2) equal interval_s within 0.5 us.
    fixed_s = the interval (s) the blocks give with zero delay and an unshifted excitation built by
    slice_selective_excitation; system: from make_system(). Returns (delay_s, center_shift_s): add a delay block of
    delay_s and rebuild that
    excitation with center_shift=center_shift_s (the RF moves later by the shift and the block grows by one raster,
    so the interval grows by raster - shift). fill_delay alone rounds to the block raster, which can leave the
    interval up to half a raster (5 us) off. Raises ValueError with the shortfall when interval_s < fixed_s."""
    r = system.block_duration_raster
    fr = system.rf_raster_time
    wanted = interval_s - fixed_s
    if wanted < -1e-12:
        raise ValueError(
            f"interval {interval_s * 1e3:.4f} ms is shorter than the blocks ({fixed_s * 1e3:.4f} ms): short by {-wanted * 1e6:.1f} us"
        )
    d = np.floor(wanted / r + 1e-9) * r
    frac = wanted - d
    shift = round((r - frac) / fr) * fr
    if frac < fr / 2 or shift >= r - 1e-12:
        return float(max(d, 0.0)), 0.0
    if shift < fr / 2:  # remainder within half an RF raster of a full block raster
        return float(d + r), 0.0
    return float(d), float(shift)


class Timeline:
    """Sequence under construction with a clock and named anchors: Timeline(system).
    Attributes: seq (the pp.Sequence), t (s, end of the last block), marks {name: [absolute times in s]}.
    add(*events, **anchors): one block; anchors are name=offset_s from the block start, e.g. exc=rf_center_time(rf),
      echo=adc_sample_time(adc, c).
    wait(anchor, target_s, *events, ahead_s=0.0, what='interval', shift=False): adds one block (events + delay; a block
      lasts as long as its longest event) so that the point ahead_s after that block lies target_s after the last
      mark of anchor. TE: wait('exc', te_s, ahead_s=<k0 offset in the readout block>); TR: wait('exc', tr_s, spoiler,
      ahead_s=rf_center_time(rf)). Raises ValueError with the shortfall in us when blocks and events already take
      longer, and when a remainder below the block raster is left; with shift=True that remainder (s, on the RF
      raster) is returned for the next event to absorb (adc_shift, center_shift, shift_s).
    mark(name, t_s): record an anchor at absolute time t_s (blocks added to seq directly, e.g. by add_epi_readout).
    interval(a, b): for every mark of b the time since the last mark of a before it (s, array); np.diff(marks[name])
      is a repetition time. These are measured from the durations of the blocks that were added."""

    def __init__(self, system):
        self.system = system
        self.seq = pp.Sequence(system)
        self.marks = {}
        self._n = 0
        self._ticks = 0

    @property
    def t(self):
        n = len(self.seq.block_events)
        r = self.system.block_duration_raster
        for i in range(self._n + 1, n + 1):
            self._ticks += int(round(self.seq.block_durations[i] / r))
        self._n = n
        return self._ticks * r

    def add(self, *events, **anchors):
        t0 = self.t
        self.seq.add_block(*events)
        for name, off in anchors.items():
            self.marks.setdefault(name, []).append(t0 + off)

    def mark(self, name, t_s):
        self.marks.setdefault(name, []).append(float(t_s))

    def wait(self, anchor, target_s, *events, ahead_s=0.0, what="interval", shift=False):
        r, fr = self.system.block_duration_raster, self.system.rf_raster_time
        per = int(round(r / fr))
        gap = self.marks[anchor][-1] + target_s - ahead_s - self.t
        need = _up(pp.calc_duration(*events), r) if events else 0.0
        if gap < need - fr / 2 - 1e-9:
            raise ValueError(
                f"{what}: requested {target_s * 1e3:.4f} ms, shortest feasible {(target_s + need - gap) * 1e3:.4f} ms: "
                f"short by {(need - gap) * 1e6:.1f} us"
            )
        n, rem = max(int(round(gap / r)), 0), 0
        if abs(gap - n * r) > fr / 2 + 1e-9:  # more than half an RF raster off the block raster
            n, rem = divmod(max(int(round(gap / fr)), 0), per)
        if rem and not shift:
            raise ValueError(
                f"{what}: requested {target_s * 1e3:.4f} ms is {rem * fr * 1e6:.0f} us above the {r * 1e6:g} us block raster: nearest "
                f"reachable {(target_s - rem * fr) * 1e3:.3f} or {(target_s + (per - rem) * fr) * 1e3:.3f} ms"
            )
        if n or events:
            self.add(*events, *([pp.make_delay(n * r)] if n else []))
        return rem * fr

    def interval(self, a, b):
        ta, tb = np.asarray(self.marks[a]), np.asarray(self.marks[b])
        return tb - ta[np.searchsorted(ta, tb, side="right") - 1]


# ---- family builders: each returns (seq, info); export(seq, info, path) writes the file and its spec ---------------
def _distinct_times(x):
    """The distinct values of x (s): a float when there is one, a sorted list of several, None when x is empty."""
    v = sorted(set(float(u) for u in np.round(np.atleast_1d(x), 9)))
    return (v[0] if len(v) == 1 else v) if v else None


def _met(what, realized, requested):
    """The builder's own last check: a realized interval more than 1 us from the request is a bug of the builder."""
    if realized is None:  # nothing to measure (a single excitation has no TR)
        return
    a, b = np.sort(np.atleast_1d(realized)), np.sort(np.atleast_1d(requested))
    if a.shape != b.shape or np.max(np.abs(a - b)) > 1e-6 + 1e-12:
        raise RuntimeError(f"{what}: built {a.tolist()} s for requested {b.tolist()} s")


def _info(family, tl, system, slice_fwhm_m=None, not_required=(), **spec):
    """info dict of a builder. spec: what the file was built for, keyed like the checker's flags; time_tol 1 us makes the
    checker FAIL a timing beyond it (without time_tol a deviation up to one block raster gets no verdict); a
    slice-selective file is rephased, so its through-slice signal factor
    must reach 0.99 (below that the checker itself warns); not_required names what the builder cannot know."""
    lim = dict(
        time_tol=1e-6,
        max_grad=round(system.max_grad / system.gamma * 1e3, 6),
        max_slew=round(system.max_slew / system.gamma, 6),
        rf_dead_time=system.rf_dead_time,
        rf_ringdown_time=system.rf_ringdown_time,
        adc_dead_time=system.adc_dead_time,
    )
    info = dict(family=family, duration_s=round(tl.t, 9), n_adc=len(tl.marks.get("echo", [])))
    if slice_fwhm_m is not None:
        info["slice_fwhm_m"] = round(slice_fwhm_m, 9)
        lim["min_slice_signal"] = 0.99
    info["spec"] = dict(
        {"not_required": list(not_required)} if not_required else {},
        **{k: v for k, v in spec.items() if v is not None},
        **lim,
    )
    return info


def _inside(system, fraction=0.95):
    """Copy of system with the gradient amplitude and slew limits scaled by fraction: the builders design every gradient
    5 % inside the limits (raster rounding moves slew and amplitude; the checker warns within 2 % of a limit)."""
    import copy

    lim = copy.copy(system)
    lim.max_grad = system.max_grad * fraction
    lim.max_slew = system.max_slew * fraction
    return lim


def _trap(system, axis, area, duration, name="duration"):
    """Trapezoid of a given area and duration; a duration too short for the area raises ValueError naming the argument."""
    try:
        return pp.make_trapezoid(axis, area=area, duration=duration, system=system)
    except (ValueError, AssertionError):
        need = shortest_trapezoid(area, system)["duration_s"]
        # pypulseq refuses about half of the durations that equal the shortest
        if abs(duration - need) < system.grad_raster_time / 2:
            return pp.make_trapezoid(axis, area=area, system=system)
        raise ValueError(
            f"{name} = {duration * 1e3:g} ms is too short for the {axis} gradient area {area:.1f} /m: at least {need * 1e6:.0f} us "
            f"(short by {(need - duration) * 1e6:.1f} us) under the gradient limits in use (the family builders use 95 % of the system limits)"
        ) from None


def _readout_at(
    lim, system, n, fov_m, dwell_s, target_s, lead_s, prephaser_s, what, oversample=1, extra=0
):
    """centered_readout whose k = 0 sample lies target_s after an anchor (within 0.5 us, through adc_shift).
    lead_s: anchor -> start of the prephaser block (s); what names the interval in the error of reach_interval.
    Returns (read, adc, pre_area, k0_s): k0_s is the time from the start of the readout block to the k = 0 sample."""
    sampling = dict(oversample=oversample, extra=extra)
    probe = centered_readout(lim, n, fov_m, dwell_s, **sampling)[1]
    k0 = adc_sample_time(probe, extra + oversample * (n // 2))
    _, shift = reach_interval(target_s, lead_s + prephaser_s + k0, system, what=what)
    read, adc, pre = centered_readout(lim, n, fov_m, dwell_s, adc_shift=shift, **sampling)
    return read, adc, pre, k0 + shift


def _split_interval(what, interval_s, fixed_s, system):
    """split_interval with the error text of reach_interval: what names the interval."""
    try:
        return split_interval(interval_s, fixed_s, system)
    except ValueError:
        raise ValueError(
            f"{what}: requested {interval_s * 1e3:.4f} ms, the blocks need at least {fixed_s * 1e3:.4f} ms: "
            f"short by {(fixed_s - interval_s) * 1e6:.1f} us"
        ) from None


def cartesian_gre(
    nx=32,
    fov_m=0.2,
    te_s=6e-3,
    tr_s=20e-3,
    flip_deg=15.0,
    slice_thickness_m=5e-3,
    dwell_s=40e-6,
    dummies=10,
    ny=None,
    rf_spoil_deg=117.0,
    spoil_cycles=4.0,
    prephaser_s=1e-3,
    spoiler_s=1.5e-3,
    system=None,
):
    """2D Cartesian RF-spoiled gradient echo, one line per TR after dummy excitations.
    nx, ny (default nx): samples per line, lines; fov_m: field of view of both axes (m); te_s, tr_s (s); flip_deg;
    slice_thickness_m: small-tip FWHM (m); dwell_s: ADC dwell (s); dummies: excitations without ADC before the first
    line (dummy_count gives a number); rf_spoil_deg: quadratic RF phase increment, followed by the ADC; spoil_cycles:
    z spoiler after the readout, in cycles across the slice; prephaser_s, spoiler_s: durations of the prephaser and of
    the rewinder + spoiler block (s); system: make_system() if None.
    Returns (seq, info): the pp.Sequence and a dict with the realized te_s, tr_s, slice_fwhm_m, duration_s, n_adc and
    spec (the expectations for check_exported_seq.py --spec; a single excitation has no TR: tr_s is None). Raises
    ValueError with the shortfall in us when TE or TR cannot be met within 1 us, or when prephaser_s or spoiler_s is
    too short for its gradient area under the limits."""
    sysm = system or make_system()
    lim = _inside(sysm)
    ny = nx if ny is None else ny
    tl = Timeline(sysm)
    rf, gz, reph = slice_selective_excitation(lim, flip_deg, slice_thickness_m, match_fwhm=True)
    c_rf = rf_center_time(rf)
    read, adc, pre, k0 = _readout_at(
        lim, sysm, nx, fov_m, dwell_s, te_s, pp.calc_duration(rf, gz) - c_rf, prephaser_s, "TE"
    )
    gx = _trap(lim, "x", pre, prephaser_s, "prephaser_s")
    gzr = _trap(lim, "z", reph, prephaser_s, "prephaser_s")
    gzs = _trap(lim, "z", spoiler_area(spoil_cycles, slice_thickness_m), spoiler_s, "spoiler_s")
    spoil = RFSpoiler(rf_spoil_deg)
    for j in line_loop(ny, dummies):
        rf.phase_offset = adc.phase_offset = spoil.next()
        gy, gyr = phase_encoding(lim, j, ny, fov_m, prephaser_s, rewinder_s=spoiler_s)
        tl.add(rf, gz, exc=c_rf)
        tl.add(gx, gy, gzr)
        tl.wait("exc", te_s, ahead_s=k0, what="TE")
        tl.add(read, adc, echo=k0) if j is not None else tl.add(read)
        tl.wait("exc", tr_s, gyr, gzs, ahead_s=c_rf, what="TR")
    te, tr = _distinct_times(tl.interval("exc", "echo")), _distinct_times(np.diff(tl.marks["exc"]))
    _met("TE", te, te_s)
    _met("TR", tr, tr_s)
    info = _info(
        "cartesian_gre",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        te=[te_s],
        tr=tr and [tr_s],
        flip=flip_deg,
        slice_thickness=slice_thickness_m,
        rf_spoil=rf_spoil_deg if ny + dummies >= 3 else None,
        min_spoil_cycles=spoil_cycles,
        matrix=[nx, ny],
        fov=[fov_m],
        monopolar=True,
        line_repeats=1,
        n_adc=ny,
        not_required=["steady_state"] + ([] if ny + dummies >= 3 else ["rf_spoil"]),
    )
    return tl.seq, dict(info, te_s=te, tr_s=tr)


def radial_gre(
    nx=32,
    spokes=24,
    fov_m=0.2,
    te_s=4e-3,
    tr_s=15e-3,
    flip_deg=12.0,
    slice_thickness_m=5e-3,
    dwell_s=40e-6,
    dummies=0,
    rf_spoil_deg=117.0,
    spoil_cycles=4.0,
    golden_angle_deg=111.246117975,
    prephaser_s=1e-3,
    spoiler_s=1.5e-3,
    system=None,
):
    """2D golden-angle radial RF-spoiled gradient echo, one spoke per TR.
    nx: samples per spoke across fov_m (m); spokes: acquired spokes (at least 2), spoke i at angle (i x golden_angle_deg) mod 180 deg
    from +kx; te_s, tr_s (s); flip_deg; slice_thickness_m (m); dwell_s (s); dummies: excitations without ADC first;
    rf_spoil_deg, spoil_cycles, prephaser_s, spoiler_s, system: as in cartesian_gre.
    Returns (seq, info) as cartesian_gre; raises ValueError with the shortfall in us when TE or TR cannot be met."""
    sysm = system or make_system()
    lim = _inside(sysm)
    tl = Timeline(sysm)
    if spokes < 2:
        raise ValueError(
            "radial_gre: one spoke does not encode the second axis: spokes must be at least 2"
        )
    rf, gz, reph = slice_selective_excitation(lim, flip_deg, slice_thickness_m, match_fwhm=True)
    c_rf = rf_center_time(rf)
    k0 = adc_sample_time(centered_readout(lim, nx, fov_m, dwell_s)[1], nx // 2)
    _, sh = reach_interval(
        te_s, pp.calc_duration(rf, gz) - c_rf + prephaser_s + k0, sysm, what="TE"
    )
    gzr = _trap(lim, "z", reph, prephaser_s, "prephaser_s")
    gzs = _trap(lim, "z", spoiler_area(spoil_cycles, slice_thickness_m), spoiler_s, "spoiler_s")
    spoil = RFSpoiler(rf_spoil_deg)
    for i in line_loop(spokes, dummies):
        ph = spoil.next()
        rf.phase_offset = ph
        pre_ev, read_ev, k0 = radial_spoke(
            lim,
            nx,
            fov_m,
            dwell_s,
            (np.deg2rad(golden_angle_deg) * (i or 0)) % np.pi,
            prephaser_s,
            adc_shift=sh,
        )
        tl.add(rf, gz, exc=c_rf)
        tl.add(*pre_ev, gzr)
        tl.wait("exc", te_s, ahead_s=k0, what="TE")
        if i is None:
            tl.add(*[e for e in read_ev if e.type != "adc"])
        else:
            for e in read_ev:
                if e.type == "adc":
                    e.phase_offset = ph
            tl.add(*read_ev, echo=k0)
        tl.wait("exc", tr_s, gzs, ahead_s=c_rf, what="TR")
    te, tr = _distinct_times(tl.interval("exc", "echo")), _distinct_times(np.diff(tl.marks["exc"]))
    _met("TE", te, te_s)
    _met("TR", tr, tr_s)
    info = _info(
        "radial_gre",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        te=[te_s],
        tr=tr and [tr_s],
        flip=flip_deg,
        slice_thickness=slice_thickness_m,
        rf_spoil=rf_spoil_deg if spokes + dummies >= 3 else None,
        min_spoil_cycles=spoil_cycles,
        matrix=[nx, nx],
        fov=[fov_m],
        n_adc=spokes,
        not_required=["steady_state", "max_gap"] + ([] if spokes + dummies >= 3 else ["rf_spoil"]),
    )
    return tl.seq, dict(info, te_s=te, tr_s=tr)


def ir_gre(
    nx=16,
    fov_m=0.2,
    ti_s=(0.05, 0.4),
    te_s=5e-3,
    period_s=1.0,
    flip_deg=20.0,
    slice_thickness_m=5e-3,
    dwell_s=40e-6,
    ny=None,
    spoil_cycles=4.0,
    inversion_s=1e-3,
    prephaser_s=1e-3,
    spoiler_s=2e-3,
    system=None,
):
    """Inversion-recovery gradient echo: one hard inversion and one line per period, a full image per TI.
    ti_s: one or several inversion times (s), inversion centre -> excitation centre; period_s: spacing of the inversion
    centres (s); te_s (s); nx, ny (default nx), fov_m (m), flip_deg, slice_thickness_m (m), dwell_s (s); spoil_cycles:
    z spoiler (cycles across the slice) after the inversion and after the readout; inversion_s, prephaser_s, spoiler_s:
    durations (s) of the hard 180, the prephaser and each spoiler; system: make_system() if None.
    Returns (seq, info): info has the realized ti_s, te_s, period_s, tr_s (excitation spacings), slice_fwhm_m,
    duration_s, n_adc and spec. Raises ValueError with the shortfall in us when a TI, TE or the period cannot be met."""
    sysm = system or make_system()
    lim = _inside(sysm)
    ny = nx if ny is None else ny
    tl = Timeline(sysm)
    tis = [float(v) for v in np.atleast_1d(ti_s)]
    inv, c_inv = hard_pulse(lim, 180.0, inversion_s, "inversion", phase_rad=0.0)
    spz = _trap(lim, "z", spoiler_area(spoil_cycles, slice_thickness_m), spoiler_s, "spoiler_s")
    k00 = adc_sample_time(centered_readout(lim, nx, fov_m, dwell_s)[1], nx // 2)
    rf0 = slice_selective_excitation(lim, flip_deg, slice_thickness_m, match_fwhm=True)[0]
    for ti in tis:
        _, cs = reach_interval(
            ti,
            pp.calc_duration(*inv) - c_inv + pp.calc_duration(spz) + rf_center_time(rf0),
            sysm,
            what="TI",
        )
        rf, gz, reph = slice_selective_excitation(
            lim, flip_deg, slice_thickness_m, center_shift=cs, match_fwhm=True
        )
        c_rf = rf_center_time(rf)
        _, sh = reach_interval(
            te_s, pp.calc_duration(rf, gz) - c_rf + prephaser_s + k00, sysm, what="TE"
        )
        k0 = k00 + sh
        read, adc, pre = centered_readout(lim, nx, fov_m, dwell_s, adc_shift=sh)
        gx = _trap(lim, "x", pre, prephaser_s, "prephaser_s")
        gzr = _trap(lim, "z", reph, prephaser_s, "prephaser_s")
        for j in range(ny):
            gy, gyr = phase_encoding(lim, j, ny, fov_m, prephaser_s, rewinder_s=spoiler_s)
            tl.add(*inv, inv=c_inv)
            tl.add(spz)
            tl.wait("inv", ti, ahead_s=c_rf, what="TI")
            tl.add(rf, gz, exc=c_rf)
            tl.add(gx, gy, gzr)
            tl.wait("exc", te_s, ahead_s=k0, what="TE")
            tl.add(read, adc, echo=k0)
            tl.wait("inv", period_s, spz, gyr, ahead_s=c_inv, what="inversion period")
    ti_r, te, per = (
        _distinct_times(tl.interval("inv", "exc")),
        _distinct_times(tl.interval("exc", "echo")),
        _distinct_times(np.diff(tl.marks["inv"])),
    )
    tr = _distinct_times(np.diff(tl.marks["exc"]))
    _met("TI", ti_r, sorted(set(tis)))
    _met("TE", te, te_s)
    _met("inversion period", per, period_s)
    info = _info(
        "ir_gre",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        ti=sorted(set(tis)),
        te=[te_s],
        tr=tr and [float(v) for v in np.atleast_1d(tr)],
        flip=flip_deg,
        slice_thickness=slice_thickness_m,
        min_inversion_spoil_cycles=spoil_cycles,
        min_spoil_cycles=spoil_cycles,
        matrix=[nx, ny],
        fov=[fov_m],
        monopolar=True,
        line_repeats=len(tis),
        n_adc=ny * len(tis),
    )
    return tl.seq, dict(info, ti_s=ti_r, te_s=te, period_s=per, tr_s=tr)


def bssfp(
    nx=16,
    fov_m=0.2,
    tr_s=8e-3,
    flip_deg=40.0,
    slice_thickness_m=5e-3,
    dwell_s=20e-6,
    dummies=20,
    ny=None,
    rf_s=1e-3,
    tbw=2,
    prephaser_s=6e-4,
    system=None,
):
    """2D balanced SSFP: zero net gradient area per TR on x, y, z, TE = TR/2, RF phase 0/180 deg with matching ADC.
    nx, ny (default nx), fov_m (m); tr_s (s); flip_deg; slice_thickness_m: small-tip FWHM (m); dwell_s (s); dummies:
    excitations without ADC first (no catalyst: check the approach to steady state by simulation; ny + dummies >= 2); rf_s, tbw: duration
    (s) and time-bandwidth product of the sinc; prephaser_s: duration of the prephaser and of the rewinder (s);
    system: make_system() if None. Returns (seq, info): info has the realized te_s, tr_s, slice_fwhm_m, duration_s,
    n_adc and spec. Raises ValueError with the shortfall in us when TR is too short or off the block raster."""
    sysm = system or make_system()
    lim = _inside(sysm)
    ny = nx if ny is None else ny
    tl = Timeline(sysm)
    if ny + dummies < 2:
        raise ValueError(
            "bssfp: a single excitation has no TR to balance: ny + dummies must be at least 2"
        )
    rf, gz, reph = slice_selective_excitation(
        lim, flip_deg, slice_thickness_m, duration=rf_s, tbw=tbw, match_fwhm=True
    )
    c_rf = rf_center_time(rf)
    k0 = adc_sample_time(centered_readout(lim, nx, fov_m, dwell_s)[1], nx // 2)
    _, sh = reach_interval(
        tr_s / 2, pp.calc_duration(rf, gz) - c_rf + prephaser_s + k0, sysm, what="TE = TR/2"
    )
    k0 += sh
    read, adc, pre = centered_readout(lim, nx, fov_m, dwell_s, adc_shift=sh)
    gx = _trap(lim, "x", pre, prephaser_s, "prephaser_s")
    gxr = _trap(lim, "x", -(pre + read.area), prephaser_s, "prephaser_s")
    gzr = _trap(lim, "z", reph, prephaser_s, "prephaser_s")
    for i, j in enumerate(line_loop(ny, dummies)):
        rf.phase_offset = adc.phase_offset = np.pi * (i % 2)
        gy, gyr = phase_encoding(lim, j, ny, fov_m, prephaser_s)
        tl.add(rf, gz, exc=c_rf)
        tl.add(gx, gy, gzr)
        tl.wait("exc", tr_s / 2, ahead_s=k0, what="TE = TR/2")
        tl.add(read, adc, echo=k0) if j is not None else tl.add(read)
        tl.wait("exc", tr_s, gxr, gyr, gzr, ahead_s=c_rf, what="TR")
    te, tr = _distinct_times(tl.interval("exc", "echo")), _distinct_times(np.diff(tl.marks["exc"]))
    _met("TE", te, tr_s / 2)
    _met("TR", tr, tr_s)
    info = _info(
        "bssfp",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        tr=[tr_s],
        te=[tr_s / 2],
        flip=flip_deg,
        slice_thickness=slice_thickness_m,
        balanced=True,
        rf_phase_cycle=180.0,
        te_half_tr=True,
        matrix=[nx, ny],
        fov=[fov_m],
        line_repeats=1,
        n_adc=ny,
    )
    return tl.seq, dict(info, te_s=te, tr_s=tr)


def spin_echo(
    nx=16,
    fov_m=0.2,
    te_s=30e-3,
    tr_s=0.3,
    slice_thickness_m=5e-3,
    dwell_s=40e-6,
    ny=None,
    crusher_cycles=2.0,
    spoil_cycles=4.0,
    prephaser_s=1e-3,
    crusher_s=1e-3,
    spoiler_s=2e-3,
    system=None,
):
    """2D spin echo: 90 deg (phase 0), crushed slice-selective 180 deg (phase 90 deg) at TE/2, one line per TR.
    nx, ny (default nx), fov_m (m); te_s, tr_s (s); slice_thickness_m (m); dwell_s (s); crusher_cycles: each crusher, in
    cycles across the slice; spoil_cycles: z spoiler after the readout; prephaser_s, crusher_s, spoiler_s: durations
    (s); system: make_system() if None. Returns (seq, info): info has the realized te_s, tr_s, refocusing_s (excitation
    centre -> refocusing centre), slice_fwhm_m, duration_s, n_adc and spec. Raises ValueError with the shortfall in us
    when TE or TR cannot be met."""
    sysm = system or make_system()
    lim = _inside(sysm)
    ny = nx if ny is None else ny
    tl = Timeline(sysm)
    r = sysm.block_duration_raster
    ref, c_ref, d_ref = refocusing_blocks(
        lim,
        spoiler_area(crusher_cycles, slice_thickness_m),
        crusher_s,
        slice_thickness_m=slice_thickness_m,
        phase_rad=np.pi / 2,
    )
    rf, gz, _ = slice_selective_excitation(lim, 90.0, slice_thickness_m, match_fwhm=True)
    fixed = pp.calc_duration(rf, gz) - rf_center_time(rf) + prephaser_s + c_ref
    d1, cs = _split_interval("TE/2", te_s / 2, fixed, sysm)
    rf, gz, reph = slice_selective_excitation(
        lim, 90.0, slice_thickness_m, center_shift=cs, match_fwhm=True
    )
    c_rf = rf_center_time(rf)
    half = fixed + d1 + (r - cs if cs else 0.0)  # realized excitation centre -> refocusing centre
    read, adc, pre, k0 = _readout_at(
        lim,
        sysm,
        nx,
        fov_m,
        dwell_s,
        te_s - half,
        d_ref - c_ref,
        prephaser_s,
        "TE/2 after the refocusing pulse",
    )
    gzr = _trap(lim, "z", reph, prephaser_s, "prephaser_s")
    gx = _trap(lim, "x", pre, prephaser_s, "prephaser_s")
    gzs = _trap(lim, "z", spoiler_area(spoil_cycles, slice_thickness_m), spoiler_s, "spoiler_s")
    for j in range(ny):
        gy, gyr = phase_encoding(lim, j, ny, fov_m, prephaser_s, rewinder_s=spoiler_s)
        tl.add(rf, gz, exc=c_rf)
        tl.add(gzr)
        tl.wait("exc", half, ahead_s=c_ref, what="TE/2")
        tl.add(*ref[0], ref=c_ref)
        tl.add(*ref[1])
        tl.add(*ref[2])
        tl.add(gx, gy)
        tl.wait("exc", te_s, ahead_s=k0, shift=False, what="TE")
        tl.add(read, adc, echo=k0)
        tl.wait("exc", tr_s, gyr, gzs, ahead_s=c_rf, what="TR")
    te, tr, tref = (
        _distinct_times(tl.interval("exc", "echo")),
        _distinct_times(np.diff(tl.marks["exc"])),
        _distinct_times(tl.interval("exc", "ref")),
    )
    _met("TE", te, te_s)
    _met("TR", tr, tr_s)
    _met("TE/2", tref, te_s / 2)
    g180 = ref[1][1]
    h1 = g180.amplitude * (rf_center_time(ref[1][0]) - g180.delay - g180.rise_time / 2)
    h2 = g180.area - h1
    # moment each side of the 180: crusher + half its slice lobe, +-5 %
    cr = abs(spoiler_area(crusher_cycles, slice_thickness_m))
    info = _info(
        "spin_echo",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        te=[te_s],
        tr=tr and [tr_s],
        flip=90.0,
        refocus_flip=180.0,
        cpmg=True,
        crusher_range=[round(0.95 * (cr + min(h1, h2)), 6), round(1.05 * (cr + max(h1, h2)), 6)],
        slice_thickness=slice_thickness_m,
        min_spoil_cycles=spoil_cycles,
        matrix=[nx, ny],
        fov=[fov_m],
        monopolar=True,
        line_repeats=1,
        n_adc=ny,
    )
    return tl.seq, dict(info, te_s=te, tr_s=tr, refocusing_s=tref)


def cpmg(
    echo_interval_s,
    crusher_area_per_m,
    n_echo=8,
    rf_s=0.5e-3,
    crusher_s=1.6e-3,
    n_samples=16,
    dwell_s=20e-6,
    recovery_s=0.1,
    system=None,
):
    """Non-selective CPMG train: hard 90 deg (phase 0), n_echo hard 180 deg (phase 90 deg), one ADC window per echo.
    echo_interval_s and crusher_area_per_m are required: they are values of the protocol and have no default.
    echo_interval_s (s, a multiple of 2 us): echo spacing; refocusing centres at (i - 1/2) x spacing and echoes at
    i x spacing after the excitation centre; a spacing that puts the refocusing centres off the 1 us RF raster raises
    ValueError with the nearest values. crusher_area_per_m: area of the z crusher on each side of every refocusing
    pulse (1/m); n_echo: number of echoes; rf_s, crusher_s: durations (s); n_samples, dwell_s: ADC samples and dwell
    (s), the centre of the ADC window lies on the echo; recovery_s: delay after the train (s); system: make_system()
    if None. No readout gradient: no image.
    Returns (seq, info): info has the realized te_s (list), echo_interval_s, duration_s, n_adc and spec. Raises
    ValueError with the shortfall in us when the spacing is too short for the pulses, crushers and ADC."""
    sysm = system or make_system()
    lim = _inside(sysm)
    tl = Timeline(sysm)
    r = sysm.block_duration_raster
    fr = sysm.rf_raster_time
    q = echo_interval_s / (2 * fr)
    if abs(q - round(q)) > 1e-6:
        lo = np.floor(q) * 2 * fr
        raise ValueError(
            f"echo spacing: {echo_interval_s * 1e3:.4f} ms puts the refocusing centres (half a spacing after the excitation) off the "
            f"{fr * 1e6:g} us RF raster: nearest {lo * 1e3:.3f} ms ({(echo_interval_s - lo) * 1e6:.1f} us shorter) or "
            f"{(lo + 2 * fr) * 1e3:.3f} ms ({(lo + 2 * fr - echo_interval_s) * 1e6:.1f} us longer)"
        )
    ex, c_ex = hard_pulse(lim, 90.0, rf_s, "excitation", phase_rad=0.0)
    tl.add(*ex, exc=c_ex)
    c0 = refocusing_blocks(
        lim, crusher_area_per_m, crusher_s, duration_s=rf_s, phase_rad=np.pi / 2
    )[1]
    for i in range(1, n_echo + 1):
        sh = tl.wait(
            "exc",
            (i - 0.5) * echo_interval_s,
            ahead_s=c0,
            what=f"echo spacing (refocusing pulse {i})",
            shift=True,
        )
        ref, c_ref, _ = refocusing_blocks(
            lim, crusher_area_per_m, crusher_s, duration_s=rf_s, phase_rad=np.pi / 2, shift_s=sh
        )
        tl.add(*ref[0], ref=c_ref)
        tl.add(*ref[1])
        tl.add(*ref[2])
        sh = tl.wait(
            "exc",
            i * echo_interval_s,
            ahead_s=sysm.adc_dead_time + n_samples * dwell_s / 2,
            what=f"echo spacing (echo {i})",
            shift=True,
        )
        adc = pp.make_adc(n_samples, dwell=dwell_s, delay=sysm.adc_dead_time + sh, system=sysm)
        tl.add(
            adc,
            pp.make_delay(_up(pp.calc_duration(adc), r)),
            echo=adc.delay + n_samples * dwell_s / 2,
        )
    tl.add(pp.make_delay(_up(recovery_s, r)))
    want = [round(i * echo_interval_s, 9) for i in range(1, n_echo + 1)]
    te = [float(v) for v in np.round(tl.interval("exc", "echo"), 9)]
    _met("echo times", te, want)
    info = _info(
        "cpmg",
        tl,
        sysm,
        None,
        te=want,
        echo_spacing=echo_interval_s if n_echo > 1 else None,
        flip=90.0,
        refocus_flip=180.0,
        cpmg=True,
        crusher_range=[
            round(0.95 * abs(crusher_area_per_m), 6),
            round(1.05 * abs(crusher_area_per_m), 6),
        ],
        n_adc=n_echo,
    )
    return tl.seq, dict(
        info, te_s=te, echo_interval_s=_distinct_times(np.round(np.diff(np.r_[0.0, te]), 7))
    )


def epi(
    nx=16,
    fov_m=0.22,
    dwell_s=10e-6,
    te_s=0.02,
    flip_deg=90.0,
    slice_thickness_m=5e-3,
    ny=None,
    echo_interval_s=None,
    oversample=1,
    extra=0,
    system=None,
):
    """Single-shot gradient-echo EPI (add_epi_readout after one slice-selective excitation).
    nx, ny (default nx), fov_m (m); dwell_s (s): (extra + oversample*(nx//2) + 0.5) x dwell must be a whole number of
    us, e.g. an even number of us; te_s: excitation centre -> the kx = ky = 0 sample (s); flip_deg; slice_thickness_m
    (m); echo_interval_s: line period (s, multiple of 10 us), None for the shortest; oversample, extra: samples per
    line, as in add_epi_readout; system: make_system() if None.
    Returns (seq, info): info has the realized te_s, echo_interval_s, n_samples, k0_index_even, k0_index_odd,
    slice_fwhm_m, duration_s, n_adc and spec. Raises ValueError with the shortfall in us when TE or the echo spacing
    cannot be met, and for a dwell that cannot give equal echo intervals."""
    sysm = system or make_system()
    lim = _inside(sysm)
    ny = nx if ny is None else ny
    tl = Timeline(sysm)
    kw = dict(
        extra_blocks=None, oversample=oversample, extra=extra, echo_interval_s=echo_interval_s
    )
    rf, gz, reph = slice_selective_excitation(lim, flip_deg, slice_thickness_m, match_fwhm=True)
    # one rephaser duration for every RF shift (a shift of up to one block raster enlarges the area to rephase)
    d_reph = shortest_trapezoid(abs(reph) + abs(gz.amplitude) * sysm.block_duration_raster, lim)[
        "duration_s"
    ]
    kw["extra_blocks"] = [_trap(lim, "z", reph, d_reph)]
    probe = add_epi_readout(pp.Sequence(sysm), lim, nx, ny, fov_m, dwell_s, **kw)
    fixed = pp.calc_duration(rf, gz) - rf_center_time(rf) + probe["t_k0"]
    d, cs = _split_interval("TE", te_s, fixed, sysm)
    if cs:
        rf, gz, reph = slice_selective_excitation(
            lim, flip_deg, slice_thickness_m, center_shift=cs, match_fwhm=True
        )
        kw["extra_blocks"] = [_trap(lim, "z", reph, d_reph)]
    tl.add(rf, gz, exc=rf_center_time(rf))
    if d > 0:
        tl.add(pp.make_delay(d))
    t0 = tl.t
    e = add_epi_readout(tl.seq, lim, nx, ny, fov_m, dwell_s, **kw)
    tl.mark("echo", t0 + e["t_k0"])
    te = _distinct_times(tl.interval("exc", "echo"))
    _met("TE", te, te_s)
    cover = [-(nx // 2), nx - nx // 2 - 1] if oversample >= 2 and e["extra"] >= 1 else None
    info = _info(
        "epi",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        epi=True,
        te=[te_s],
        echo_spacing=round(float(e["line_period"]), 9) if ny > 1 else None,
        flip=flip_deg,
        slice_thickness=slice_thickness_m,
        matrix=[nx, ny],
        fov=[fov_m],
        kx_cover=cover,
        line_repeats=1,
        n_adc=ny,
    )
    return tl.seq, dict(
        info,
        n_adc=ny,
        te_s=te,
        echo_interval_s=round(float(e["line_period"]), 9),
        n_samples=e["n_samples"],
        k0_index_even=e["k0_index_even"],
        k0_index_odd=e["k0_index_odd"],
    )


def gre_line(
    nx=14,
    fov_m=0.23,
    dwell_s=16e-6,
    te_s=5.0037e-3,
    oversample=1,
    extra=0,
    flip_deg=12.0,
    slice_thickness_m=5e-3,
    pause_s=5e-3,
    ny=None,
    prephaser_s=1e-3,
    system=None,
):
    """Unspoiled gradient-echo lines with a sub-raster TE and an optional oversampled, extended readout.
    A sampling and timing example (no RF spoiling, no spoiler, no rewinder): for imaging use cartesian_gre.
    nx, ny (default nx), fov_m (m), dwell_s (s); te_s (s), met within 0.5 us through adc_shift; oversample, extra:
    N = oversample*nx + 2*extra samples per line as in centered_readout (2, >= 1 covers [-nx/2, nx/2 - 1]/fov with a
    margin); flip_deg; slice_thickness_m (m); pause_s: delay after each readout (s); prephaser_s (s); system:
    make_system() if None. Returns (seq, info): info has the realized te_s, tr_s, n_samples, k0_index, slice_fwhm_m,
    duration_s, n_adc and spec. Raises ValueError with the shortfall in us when TE cannot be met."""
    sysm = system or make_system()
    lim = _inside(sysm)
    ny = nx if ny is None else ny
    tl = Timeline(sysm)
    c = extra + oversample * (nx // 2)
    rf, gz, reph = slice_selective_excitation(lim, flip_deg, slice_thickness_m, match_fwhm=True)
    c_rf = rf_center_time(rf)
    read, adc, pre, k0 = _readout_at(
        lim,
        sysm,
        nx,
        fov_m,
        dwell_s,
        te_s,
        pp.calc_duration(rf, gz) - c_rf,
        prephaser_s,
        "TE",
        oversample,
        extra,
    )
    gx = _trap(lim, "x", pre, prephaser_s, "prephaser_s")
    gzr = _trap(lim, "z", reph, prephaser_s, "prephaser_s")
    for j in range(ny):
        tl.add(rf, gz, exc=c_rf)
        tl.add(gx, phase_encoding(lim, j, ny, fov_m, prephaser_s)[0], gzr)
        tl.wait("exc", te_s, ahead_s=k0, what="TE")
        tl.add(read, adc, echo=k0)
        tl.add(pp.make_delay(_up(pause_s, sysm.block_duration_raster)))
    te, tr = (
        _distinct_times(tl.interval("exc", "echo")),
        _distinct_times(np.diff(tl.marks["exc"])) if ny > 1 else None,
    )
    _met("TE", te, te_s)
    cover = [-(nx // 2), nx - nx // 2 - 1] if oversample >= 2 and extra >= 1 else None
    info = _info(
        "gre_line",
        tl,
        sysm,
        slice_fwhm(rf, gz),
        te=[te_s],
        tr=None if tr is None else [tr],
        flip=flip_deg,
        slice_thickness=slice_thickness_m,
        matrix=[nx, ny],
        fov=[fov_m],
        monopolar=True,
        kx_cover=cover,
        line_repeats=1,
        n_adc=ny,
        not_required=["steady_state", "min_spoil_cycles"],
    )
    return tl.seq, dict(info, te_s=te, tr_s=tr, n_samples=adc.num_samples, k0_index=c)


FAMILIES = (
    "cartesian_gre",
    "radial_gre",
    "ir_gre",
    "bssfp",
    "spin_echo",
    "cpmg",
    "epi",
    "gre_line",
)


def export(seq, info, path):
    """Write a built sequence and the expectations it was built for.
    seq, info: as returned by a family builder; path: the .seq file to write. Also writes <path without .seq>.spec.json
    = info['spec'], keyed by the long flag names of check_exported_seq.py with - written as _ (te, tr, matrix, ...), so
    that `python check_exported_seq.py file.seq --spec file.spec.json --strict` is the next command.
    Returns (seq_path, spec_path). Raises RuntimeError when pypulseq's timing check of seq fails."""
    ok, err = seq.check_timing()
    if not ok:
        raise RuntimeError("pypulseq timing check failed: " + "; ".join(str(e) for e in err[:3]))
    path = str(path)
    spec_path = (path[:-4] if path.endswith(".seq") else path) + ".spec.json"
    seq.set_definition("Name", str(info.get("family", "sequence")))
    seq.write(path)
    with open(spec_path, "w") as f:
        _json.dump(info["spec"], f, indent=1)
        f.write("\n")
    return path, spec_path


# ---- simulation ----------------------------------------------------------------------------------------------------
def through_slice(x, y, rho, thickness_m, n, *maps):
    """Repeat a flat object at n positions through the slice, so that a simulation shows slice profile, spoiling and
    crusher effects (each simulated spin is a point: an object at z = 0 cannot dephase along z).
    x, y (m), rho: arrays of equal size, flattened; thickness_m: extent along z (m), centred on z = 0; n: positions
    z = (i + 0.5)/n x thickness_m - thickness_m/2; take n larger than the largest gradient moment across thickness_m in
    cycles (n equally spaced spins do not see a moment of exactly n cycles); maps: further per-spin arrays (T1, T2,
    ...) repeated alike. Returns (x, y, z, rho, *maps), each of size n x x.size, ordered [position, spin]; rho is
    divided by n, so the summed density is unchanged. The simulation costs n times more."""
    x, y, rho = (np.asarray(a, float).ravel() for a in (x, y, rho))
    z = (np.arange(n) + 0.5) / n * thickness_m - thickness_m / 2

    def at_every_z(a):
        return np.tile(np.asarray(a, float).ravel(), n)

    return (at_every_z(x), at_every_z(y), np.repeat(z, x.size), at_every_z(rho) / n) + tuple(
        at_every_z(m) for m in maps
    )


def _note_run(backend, spins, samples, seconds):
    """Store the size and time of the last simulation in the status file of this folder (never fatal)."""
    try:
        st = _read_status(".") or {"stage": "ready"}
        st["last_run"] = dict(
            backend=backend,
            spins=int(spins),
            adc_samples=int(samples),
            seconds=max(round(seconds, 3), 0.001),
        )
        with open(_STATUS + ".tmp", "w") as f:
            _json.dump(st, f)
        _os.replace(_STATUS + ".tmp", _STATUS)
    except OSError:
        pass


def simulate_with_koma(
    seq_file,
    x,
    y,
    z,
    rho,
    T1,
    T2,
    T2s=None,
    B0_Hz=None,
    rf_step_s=5e-6,
    dt_s=1e-5,
    gmax_T_m=0.032,
    smax_T_m_s=130.0,
    backend="komamripy",
    julia=None,
    julia_project=None,
):
    """Bloch-simulate an exported .seq with KomaMRI; prints spins x ADC samples before and the seconds after.
    seq_file: path of the exported file; x, y, z (m), rho, T1, T2, T2s (s; default T2), B0_Hz (Hz): flat arrays of equal
    size, one entry per spin; zero-density spins are dropped. rf_step_s, dt_s: time steps during RF and elsewhere (s);
    gmax_T_m, smax_T_m_s: scanner limits (T/m, T/m/s). Returns dict with
      samples  complex (n_adc_events, n_samples) in chronological ADC order (ADC phase offsets applied); KomaMRI with
               pypulseq's k gives samples = sum(rho * exp(-2 pi i k.r)): deliver them as they are (never conjugate,
               rescale or reorder; reconstruct with exp(+2 pi i k.r)),
      k        (n_adc_events, n_samples, 3) cycles/m from pypulseq calculate_kspace,
      t        (n_adc_events, n_samples) absolute ADC sample times (s).
    backend='komamripy' (pip install komamripy; its first call installs Julia + KomaMRI, several minutes).
    backend='julia' runs scripts/koma_sim.jl with julia (executable) and julia_project (folder with KomaMRICore +
    KomaMRIFiles); both default to MRFOUNDRY_JULIA / MRFOUNDRY_KOMA_PROJECT, then to the install that
    setup_koma_julia.sh recorded in ./koma_status.json. Both backends give the same signal (tested). The size and time
    of the run are stored in ./koma_status.json; the next call prints an estimate from them.
    Each spin is a point isochromat: gradient spoiling cannot dephase within a voxel (see through_slice)."""
    x, y, z, rho, T1, T2 = map(lambda a: np.asarray(a, float).ravel(), (x, y, z, rho, T1, T2))
    T2s = T2 if T2s is None else np.asarray(T2s, float).ravel()
    dw = np.zeros_like(x) if B0_Hz is None else 2 * np.pi * np.asarray(B0_Hz, float).ravel()
    m = rho > 0
    s = pp.Sequence()
    s.read(str(seq_file))
    ns = [s.get_block(i).adc.num_samples for i in s.block_events if s.get_block(i).adc is not None]
    last = (_read_status(".") or {}).get("last_run") or {}
    est = ""
    if last.get("seconds") and last.get("spins") and last.get("adc_samples"):
        est = (
            f"; the last run took {last['seconds']} s for {last['spins']} x {last['adc_samples']}: about "
            f"{last['seconds'] * int(m.sum()) * sum(ns) / (last['spins'] * last['adc_samples']):.0f} s at that rate"
        )
    print(
        f"KomaMRI ({backend}): {int(m.sum())} spins x {sum(ns)} ADC samples in {len(ns)} ADC events{est}",
        flush=True,
    )
    t0 = _time.time()
    if backend == "julia":
        raw = _koma_julia(
            seq_file,
            [x[m], y[m], z[m], rho[m], T1[m], T2[m], T2s[m], dw[m]],
            rf_step_s,
            dt_s,
            gmax_T_m,
            smax_T_m_s,
            julia,
            julia_project,
        )
    else:
        import komamripy as km

        obj = km.Phantom(
            name="object",
            x=x[m],
            y=y[m],
            z=z[m],
            ρ=rho[m],
            T1=T1[m],
            T2=T2[m],
            T2s=T2s[m],
            Δw=dw[m],
        )
        scanner = km.Scanner(limits=km.HardwareLimits(Gmax=gmax_T_m, Smax=smax_T_m_s))
        params = {
            "return_type": "mat",
            "gpu": False,
            "precision": "f64",
            "Δt_rf": rf_step_s,
            "Δt": dt_s,
        }
        raw = (
            np.asarray(
                km.simulate(obj, km.files.read_seq(str(seq_file)), scanner, sim_params=params)
            )
            .copy()
            .ravel()
        )
    sec = _time.time() - t0
    print(f"KomaMRI: done in {sec:.1f} s", flush=True)
    _note_run(backend, m.sum(), sum(ns), sec)
    try:  # the dict output where pypulseq has it (the tuple prints a notice)
        kd = s.calculate_kspace(output_as_dict=True)
        k, ta = kd["k_traj_adc"], kd["t_adc"]
    except TypeError:
        k, _, _, _, ta = s.calculate_kspace()
    assert len(set(ns)) == 1 and raw.size == sum(ns), (
        "unequal ADC lengths: reshape per event yourself"
    )
    n = ns[0]
    return {
        "samples": raw.reshape(len(ns), n),
        "k": np.asarray(k).T.reshape(len(ns), n, 3),
        "t": np.asarray(ta).reshape(len(ns), n),
    }


def _koma_julia(seq_file, arrays, rf_step_s, dt_s, gmax, smax, julia=None, project=None):
    """Run koma_sim.jl in a subprocess: phantom as raw float64 (n, then 8 arrays), signal back as raw complex128."""
    import shutil
    import subprocess
    import tempfile

    st = _read_status(".") or {}
    st = st if st.get("stage") == "ready" else {}
    julia = julia or _os.environ.get("MRFOUNDRY_JULIA") or st.get("julia") or shutil.which("julia")
    project = project or _os.environ.get("MRFOUNDRY_KOMA_PROJECT") or st.get("project")
    if not julia or not project:
        raise RuntimeError(
            "backend=julia needs julia= (or MRFOUNDRY_JULIA) and julia_project= (or MRFOUNDRY_KOMA_PROJECT), or a finished "
            "setup_koma_julia.sh in this folder (python mrfoundry_seqlib.py --sim-status)"
        )
    script = _os.path.join(_script_dir(), "koma_sim.jl")
    with tempfile.TemporaryDirectory(dir=".") as d:
        fin, fout = _os.path.join(d, "phantom.bin"), _os.path.join(d, "signal.bin")
        with open(fin, "wb") as f:
            np.array([arrays[0].size], np.int64).tofile(f)
            for a in arrays:
                np.ascontiguousarray(a, np.float64).tofile(f)
        cmd = [
            julia,
            f"--project={project}",
            script,
            str(seq_file),
            fin,
            fout,
            repr(dt_s),
            repr(rf_step_s),
            repr(gmax),
            repr(smax),
        ]
        env = dict(_os.environ)
        depot = _os.path.join(_os.path.dirname(_os.path.abspath(project)), "depot")
        if "JULIA_DEPOT_PATH" not in env and _os.path.isdir(depot):
            env["JULIA_DEPOT_PATH"] = depot  # setup_koma_julia.sh layout
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if r.returncode != 0:
            raise RuntimeError("koma_sim.jl failed: " + (r.stderr or r.stdout)[-2000:])
        return np.fromfile(fout, np.complex128)


def relative_difference_up_to_phase(a, b):
    """Relative difference ||a e^{i phi} - b|| / ||b|| at the constant phase phi that minimizes it.
    a: a delivered simulated signal; b: a fresh simulation of the same exported file; complex arrays of equal shape.
    Returns a float; a constant receiver phase does not count. Raises ValueError when the shapes differ."""
    a = np.asarray(a, complex).ravel()
    b = np.asarray(b, complex).ravel()
    if a.shape != b.shape:
        raise ValueError(
            f"shapes differ: {a.shape} vs {b.shape} (number of ADC events, their order or their length)"
        )
    phi = np.angle(np.vdot(a, b))  # minimizing phase (0 when a and b are orthogonal)
    return float(np.linalg.norm(a * np.exp(1j * phi) - b) / np.linalg.norm(b))


def replay_check(
    seq_file, delivered, x, y, z, rho, T1, T2, T2s=None, B0_Hz=None, tol=0.01, post=None, **kw
):
    """Self-check before delivering: re-simulate the exported file with KomaMRI from scratch and compare.
    seq_file, x, y, z, rho, T1, T2, T2s, B0_Hz and kw (backend, julia, ...): as in simulate_with_koma. delivered: the raw
    signal you deliver (n_adc, n_samples), chronological. post: optional function applied to the fresh samples exactly
    as your pipeline does after simulation (a weighting of the whole object); it must not conjugate, rescale, reorder
    or demodulate again. tol: largest accepted relative difference (default 0.01: two simulations of one file agree to
    numerical precision, so any larger value means another file, object or processing). A signal combined from
    several simulations (one per tissue, each weighted) is checked the same way: simulate each part with
    simulate_with_koma from scratch, combine as your pipeline does and compare with relative_difference_up_to_phase.
    Prints one PASS or FAIL line and returns the difference (a constant phase removed); raises AssertionError above
    tol. Catches simulating another file, output of another simulator, conjugation, Julia column-major reshapes,
    dropped spins and scale changes. It does not test the sequence: an object at z = 0 passes with wrong slice
    selection, spoiling or crushers (check those on the export, or simulate through_slice)."""
    fresh = simulate_with_koma(seq_file, x, y, z, rho, T1, T2, T2s=T2s, B0_Hz=B0_Hz, **kw)[
        "samples"
    ]
    if post is not None:
        fresh = post(fresh)
    d = relative_difference_up_to_phase(delivered, fresh)
    print(
        f"{'PASS' if d <= tol else 'FAIL'} replay check: difference to a fresh KomaMRI simulation {d:.2e}, constant phase removed (tol {tol:g})"
    )
    if d > tol:
        raise AssertionError(
            f"delivered signal differs from a KomaMRI replay of {seq_file} by {d:.3g}"
        )
    return d


def kspace_grid(samples, k, fov_m, n, group=None, drop_off_grid=False):
    """Place simulated samples on a Cartesian grid, n = (ny, nx), fov_m = scalar or (fx, fy), from the EXPORTED k.
    samples, k: per-ADC arrays from simulate_with_koma ((n_adc, ns) and (n_adc, ns, 3), cycles/m). group: optional int
    per ADC (echo index, TI index, ...). Returns complex (n_groups, ny, nx) with
    grid[g, j, i] = sample at ky = (j - ny//2)/fy, kx = (i - nx//2)/fx; raises ValueError if a sample is off-grid,
    duplicated or missing, so line order and readout polarity are handled automatically.
    drop_off_grid=True (oversampled or extended readouts): samples between grid points or outside the matrix are
    ignored; every grid point must still be sampled exactly once per group. ADC events whose ky is not on the grid
    (navigators) must be removed before the call."""
    ny, nx = n
    fx, fy = (fov_m, fov_m) if np.isscalar(fov_m) else fov_m
    group = np.zeros(len(samples), int) if group is None else np.asarray(group, int)
    G = group.max() + 1
    out = np.zeros((G, ny, nx), complex)
    seen = np.zeros((G, ny, nx), int)
    for a in range(len(samples)):
        ix = np.asarray(k[a])[:, 0] * fx + nx // 2
        iy = np.asarray(k[a])[:, 1] * fy + ny // 2
        ri, rj = np.rint(ix).astype(int), np.rint(iy).astype(int)
        ok = (
            (abs(ix - ri) <= 1e-3)
            & (abs(iy - rj) <= 1e-3)
            & (ri >= 0)
            & (ri < nx)
            & (rj >= 0)
            & (rj < ny)
        )
        if not drop_off_grid and not ok.all():
            raise ValueError(
                f"ADC {a}: samples are not on the Cartesian grid (check prephaser area, dwell, FOV; "
                f"oversampled or extended readouts need drop_off_grid=True)"
            )
        sa = np.asarray(samples[a])
        out[group[a], rj[ok], ri[ok]] = sa[ok]
        np.add.at(seen[group[a]], (rj[ok], ri[ok]), 1)
    if seen.max() > 1 or seen.min() < 1:
        raise ValueError(
            f"grid coverage: duplicated {int((seen > 1).sum())}, missing {int((seen < 1).sum())} samples"
        )
    return out


def plot_waveforms(seq_file, png, t_window=None):
    """Plot RF magnitude and phase, Gx/Gy/Gz (mT/m) and ADC sample times read back from an exported .seq (headless).
    seq_file: the .seq path; png: output image path; t_window: (t0, t1) in s, default the whole file. Returns png.
    Needs matplotlib."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s = pp.Sequence()
    s.read(str(seq_file))
    w = list(s.waveforms())[:3]
    t = 0.0
    rf_t, rf_a, adc_t = [], [], []
    for i in s.block_events:
        b = s.get_block(i)
        if b.rf is not None:
            rf_t.append(t + b.rf.delay + np.asarray(b.rf.t))
            rf_a.append(np.asarray(b.rf.signal) * np.exp(1j * b.rf.phase_offset))
        if b.adc is not None:
            adc_t.append(t + b.adc.delay + (np.arange(b.adc.num_samples) + 0.5) * b.adc.dwell)
        t += pp.calc_duration(b)
    t0, t1 = t_window or (0, t)
    fig, ax = plt.subplots(5, 1, sharex=True, figsize=(10, 8))
    for x, a in zip(rf_t, rf_a):
        m = (x >= t0) & (x <= t1)
        ax[0].plot(x[m] * 1e3, abs(a[m]), "k")
        ax[1].plot(x[m] * 1e3, np.angle(a[m]), "k.", ms=1)
    for x in adc_t:
        m = (x >= t0) & (x <= t1)
        ax[0].plot(x[m] * 1e3, np.zeros(m.sum()), "r|", ms=4)
    for j, name in enumerate(["Gx", "Gy", "Gz"]):
        if j < len(w) and len(w[j][0]):
            m = (w[j][0] >= t0) & (w[j][0] <= t1)
            ax[j + 2].plot(w[j][0][m] * 1e3, w[j][1][m] / 42.576e6 * 1e3)
        ax[j + 2].set_ylabel(name + " mT/m")
    ax[0].set_ylabel("|RF| Hz, ADC red")
    ax[1].set_ylabel("RF phase")
    ax[-1].set_xlabel("time (ms)")
    fig.tight_layout()
    fig.savefig(png, dpi=110)
    plt.close(fig)
    return png


# ---- command line: build ---------------------------------------------------------------------------------------------
def _signature(fn):
    return [(p.name, p.default) for p in _inspect.signature(fn).parameters.values()]


def _build_cli(argv):
    """build --list | build FAMILY --out file.seq [name=value ...]: one command writes a valid file and its spec."""
    system_params = _signature(make_system)
    sys_args = [n for n, _ in system_params]
    limits = " ".join(f"{n}={d:g}" for n, d in system_params)
    usage = (
        "usage: python mrfoundry_seqlib.py build --list\n       python mrfoundry_seqlib.py build FAMILY --out file.seq [name=value ...]\n"
        f"families: {', '.join(FAMILIES)}\nsystem limits, for every family: " + limits
    )
    # an argument without a default: a protocol value the caller must give
    none = _inspect.Parameter.empty
    if "--list" in argv:
        for name in FAMILIES:
            fn = globals()[name]
            print(f"{name}: " + _inspect.getdoc(fn).splitlines()[0])
            print(
                "    "
                + " ".join(
                    f"{n}=REQUIRED" if d is none else f"{n}={d}"
                    for n, d in _signature(fn)
                    if n != "system"
                )
            )
        print(
            "REQUIRED: no default, give name=value. Every family also takes the system limits: "
            + limits
        )
        print("arguments in full: python mrfoundry_seqlib.py --api FAMILY")
        return 0
    if (
        not argv
        or argv[0] not in FAMILIES
        or "--out" not in argv
        or argv.index("--out") + 1 >= len(argv)
    ):
        print(usage)
        return 2
    fn = globals()[argv[0]]
    out = argv[argv.index("--out") + 1]
    kw, skw = {}, {}
    params = _signature(fn)
    names = [n for n, _ in params if n != "system"]
    required = [n for n, d in params if d is none]
    for a in [a for i, a in enumerate(argv[1:], 1) if a != "--out" and argv[i - 1] != "--out"]:
        key, eq, val = a.partition("=")
        if not eq or key not in names + sys_args:
            print(
                f"{argv[0]}: unknown argument {a!r}; arguments: {' '.join(names)}; system limits: {' '.join(sys_args)}"
            )
            return 2
        try:
            val = _ast.literal_eval(val)
        except (ValueError, SyntaxError):
            pass
        (skw if key in sys_args else kw)[key] = val
    missing = [n for n in required if n not in kw]
    if missing:
        print(
            f"{argv[0]}: required and without a default: "
            + " ".join(f"{n}=VALUE" for n in required)
            + "; missing: "
            + " ".join(missing)
            + f" (units: python mrfoundry_seqlib.py --api {argv[0]})"
        )
        return 2
    try:
        seq, info = fn(system=make_system(**skw), **kw)
        seq_path, spec_path = export(seq, info, out)
    except (ValueError, TypeError, RuntimeError) as e:
        print(f"cannot build {argv[0]}: {e}")
        return 1
    print(f"wrote {seq_path} ({argv[0]}: {info['n_adc']} ADC events, {info['duration_s']:.4g} s)")
    print(
        "realized: "
        + ", ".join(
            f"{k} = {v}"
            for k, v in info.items()
            if k not in ("spec", "family", "n_adc", "duration_s")
        )
    )
    print(f"wrote {spec_path} (the expectations this file was built for)")
    print(
        f"next: python {_os.path.join(_script_dir(), 'check_exported_seq.py')} {seq_path} --spec {spec_path} --strict"
    )
    return 0


if __name__ == "__main__":
    if len(_sys.argv) > 1 and _sys.argv[1] == "build":
        _sys.exit(_build_cli(_sys.argv[2:]))
    print((__doc__ or "").strip().split("\n\n")[1])
    _sys.exit(2)
