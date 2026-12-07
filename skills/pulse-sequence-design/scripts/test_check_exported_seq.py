"""Tests for check_exported_seq (python test_check_exported_seq.py; no simulator needed).

  python test_check_exported_seq.py                 every test; stops at the first failure
  python test_check_exported_seq.py --keep-going    every test; one PASS or FAIL line each
  python test_check_exported_seq.py NAME [NAME ...] the named tests (names are printed by a full run)

Each fixture builder writes a small sequence with pypulseq and has switches that plant one error each; the tests
check the measured values against closed forms or an independent calculation and that every planted error FAILS
its item. The builders here exist to build wrong sequences too: build your own sequence from mrfoundry_seqlib.py.
Files are written to a temporary folder that is removed at the end.
"""

import contextlib
import io
import json
import logging
import os
import runpy
import subprocess
import sys
import tempfile
import warnings

import numpy as np
import pypulseq as pp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mrfoundry_seqlib import (  # noqa: E402
    make_system,
    slice_selective_excitation,
    centered_readout,
    rf_center_time,
    adc_sample_time,
    fill_delay,
    RFSpoiler,
    spoiler_area,
    add_epi_readout,
    split_interval,
    kspace_grid,
)
import check_exported_seq as ces  # noqa: E402
from check_exported_seq import measure  # noqa: E402

G = 42.576e6
CHECKER = os.path.join(HERE, "check_exported_seq.py")


# ---------------------------------------------------------------------------------------------------------------------
# fixture builders
def add_delay(seq, d):
    """A delay block of d seconds; no block for d = 0."""
    if d > 0:
        seq.add_block(pp.make_delay(d))


def write_checked(seq, path):
    """Write a sequence that passes pypulseq's timing check to path; returns path."""
    ok, err = seq.check_timing()
    assert ok, err[:2]
    seq.write(path)
    return path


def cartesian_gre(
    path,
    n=32,
    fov=0.2,
    te=6e-3,
    tr=20e-3,
    flip=15,
    sl=5e-3,
    dwell=40e-6,
    dummies=10,
    dummy_adc=False,
):
    """Single-echo 2D Cartesian spoiled GRE, one phase-encode line per TR after dummy excitations."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, flip, sl)
    read, adc, pre = centered_readout(sysm, n, fov, dwell)
    spoil = RFSpoiler()
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    for j in [None] * dummies + list(range(n)):
        ph = spoil.next()
        rf.phase_offset = ph
        adc.phase_offset = ph
        ky = 0.0 if j is None else (j - n // 2) / fov
        gx = pp.make_trapezoid("x", area=pre, duration=tpre, system=sysm)
        gy = pp.make_trapezoid("y", area=ky, duration=tpre, system=sysm)
        gzr = pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm)
        d = fill_delay(
            te, (exc - rf_center_time(rf)) + tpre + adc_sample_time(adc, n // 2), what="TE"
        )
        seq.add_block(rf, gz)
        seq.add_block(gx, gy, gzr)
        add_delay(seq, d)
        seq.add_block(read, adc) if (j is not None or dummy_adc) else seq.add_block(read)
        gyr = pp.make_trapezoid("y", area=-ky, duration=1.5e-3, system=sysm)
        gzs = pp.make_trapezoid("z", area=spoiler_area(4, sl), duration=1.5e-3, system=sysm)
        used = exc + tpre + d + pp.calc_duration(read, adc)
        seq.add_block(gyr, gzs, pp.make_delay(fill_delay(tr, used, what="TR")))
    return write_checked(seq, path)


def gre(
    path,
    n=12,
    fov=0.3,
    te=5e-3,
    tr=12e-3,
    flip=12,
    sl=4e-3,
    dwell=20e-6,
    dummies=4,
    nz=None,
    encode_kz=True,
    reph_scale=1.0,
    adc_phase="rf",
    spoiler=True,
    spoil_axis="z",
    pe_rewind=True,
    repeat_line=None,
    every_other_line=False,
    slices=1,
    fatsat=False,
    echoes=1,
    te_scale=1.0,
):
    """Spoiled GRE with one switch per planted error. nz: 3-D partitions (encode_kz=False never encodes them);
    reph_scale: slice rephaser area factor; adc_phase 'rf' or 'zero'; spoil_axis 'z' (4 cycles per slice) or 'x'
    (3 cycles per voxel); repeat_line: that line is replaced by the one before; every_other_line: half the ky lines;
    slices: interleaved slices by RF frequency offset, TR per slice; fatsat: a pulse tagged 'saturation' before every
    excitation; echoes: gapless readouts per excitation of alternating polarity, the last one forward, so an even number
    starts on a reversed readout (te: the first echo); te_scale: realized TE = te_scale x te."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, flip, sl)
    read, adc, pre = centered_readout(sysm, n, fov, dwell)
    train = [read if (echoes - e) % 2 else pp.scale_grad(read, -1) for e in range(echoes)]
    k0 = n // 2  # the k = 0 sample of the first readout
    if train[0] is not read:  # reversed: down the grid from where a forward readout ends
        pre, k0 = pre + read.area, n - 1 - k0
    spoil = [RFSpoiler() for _ in range(slices)]
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    fz = (nz or 1) * sl
    fs = pp.make_gauss_pulse(
        np.deg2rad(110),
        duration=8e-3,
        bandwidth=440,
        freq_offset=-440,
        delay=sysm.rf_dead_time,
        system=sysm,
        use="saturation",
    )
    gfs = pp.make_trapezoid("z", area=spoiler_area(4, sl), duration=2e-3, system=sysm)
    d = fill_delay(
        te * te_scale, (exc - rf_center_time(rf)) + tpre + adc_sample_time(adc, k0), what="TE"
    )
    lines = [j for j in range(n) if not (every_other_line and j % 2)]
    for j, l in [(None, 0)] * dummies + [(j, l) for l in range(nz or 1) for j in lines]:
        for s_ in range(slices):
            ph = spoil[s_].next()
            rf.phase_offset = ph
            adc.phase_offset = ph if adc_phase == "rf" else 0.0
            rf.freq_offset = gz.amplitude * (s_ - (slices - 1) / 2) * 3 * sl
            jj = j if (j is None or repeat_line is None or j != repeat_line) else j - 1
            ky = 0.0 if jj is None else (jj - n // 2) / fov
            kz = (l - nz // 2) / fz if (nz and encode_kz and j is not None) else 0.0
            used = 0.0
            if fatsat:
                seq.add_block(fs)
                seq.add_block(gfs)
                used += pp.calc_duration(fs) + pp.calc_duration(gfs)
            seq.add_block(rf, gz)
            seq.add_block(
                pp.make_trapezoid("x", area=pre, duration=tpre, system=sysm),
                pp.make_trapezoid("y", area=ky, duration=tpre, system=sysm),
                pp.make_trapezoid("z", area=reph * reph_scale + kz, duration=tpre, system=sysm),
            )
            add_delay(seq, d)
            for g_ in train:
                seq.add_block(g_, adc) if j is not None else seq.add_block(g_)
            used += exc + tpre + d + echoes * pp.calc_duration(read, adc)
            ev = (
                [pp.make_trapezoid("y", area=-ky, duration=1.5e-3, system=sysm)]
                if (pe_rewind and ky)
                else []
            )
            if spoiler and spoil_axis == "x":
                ev.append(pp.make_trapezoid("x", area=3 * n / fov, duration=1.5e-3, system=sysm))
            zarea = (spoiler_area(4, sl) if (spoiler and spoil_axis == "z") else 0.0) - kz
            if zarea:
                ev.append(pp.make_trapezoid("z", area=zarea, duration=1.5e-3, system=sysm))
            seq.add_block(*ev, pp.make_delay(fill_delay(tr / slices, used, what="TR")))
    return write_checked(seq, path)


# readouts per excitation of the bipolar gre() fixtures: even, so the train starts on a reversed readout, and more
# than two, so both echo spacings occur
ECHOES = 8
# their readout and timing (m, s). n even: k = 0 is one sample apart on forward and reversed readouts. n x dwell on the
# gradient raster: the reversed readouts are on the grid. dwell above one block raster (10 us): a request of the line
# period is outside the band; short: the upper bound at the line period shows a slack of one dwell or more.
# te - (n - 1) / 2 x dwell on the block raster: the builder realizes te. tr with room for the train
BIPOLAR = dict(n=10, fov=0.4, dwell=13e-6, te=59.9985e-3, tr=65.7e-3)


def bipolar_gre(path, dwell=BIPOLAR["dwell"]):
    """gre() with ECHOES echoes and the values of BIPOLAR, at another dwell time (s) if given. Returns (path, line period
    in s: the duration of one readout)."""
    read = centered_readout(make_system(), BIPOLAR["n"], BIPOLAR["fov"], dwell)[0]
    return gre(path, echoes=ECHOES, **dict(BIPOLAR, dwell=dwell)), pp.calc_duration(read)


def bipolar_echo_times(line_period):
    """Echo times (s) of bipolar_gre() at the dwell time of BIPOLAR, in closed form: the first at te, the readouts
    line_period apart, k = 0 one sample (dwell) later on a forward readout than on a reversed one."""
    return [BIPOLAR["te"] + e * line_period + e % 2 * BIPOLAR["dwell"] for e in range(ECHOES)]


def radial(
    path,
    n=32,
    spokes=31,
    fov=0.2,
    te=4e-3,
    tr=10e-3,
    flip=20,
    sl=5e-3,
    dwell=40e-6,
    golden=False,
    grad_scale=1.0,
    one_angle=False,
    angles=None,
):
    """2D radial spoiled GRE of spokes through the centre: spoke i at angle i 2 pi / spokes over the full turn (an odd
    count gives 2 x spokes directions pi / spokes apart); golden: i x 111.246 deg mod 180; angles: the list to use (rad).
    grad_scale scales the readout and its prephaser; one_angle puts every spoke at angle 0."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, flip, sl)
    read, adc, pre = centered_readout(sysm, n, fov, dwell)
    spoil = RFSpoiler()
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    d = fill_delay(te, (exc - rf_center_time(rf)) + tpre + adc_sample_time(adc, n // 2), what="TE")
    if grad_scale != 1.0:
        read = pp.scale_grad(read, grad_scale)
    if angles is None:
        angles = [
            0.0
            if one_angle
            else ((i * np.deg2rad(111.246117975)) % np.pi if golden else i * 2 * np.pi / spokes)
            for i in range(spokes)
        ]
    for a in angles:
        ph = spoil.next()
        rf.phase_offset = ph
        adc.phase_offset = ph
        gx = pp.make_trapezoid("x", area=pre * grad_scale, duration=tpre, system=sysm)
        gzr = pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm)
        seq.add_block(rf, gz)
        seq.add_block(*pp.rotate(gx, gzr, angle=a, axis="z"))
        add_delay(seq, d)
        seq.add_block(*pp.rotate(read, adc, angle=a, axis="z"))
        gzs = pp.make_trapezoid("z", area=spoiler_area(4, sl), duration=1.5e-3, system=sysm)
        seq.add_block(
            gzs,
            pp.make_delay(fill_delay(tr, exc + tpre + d + pp.calc_duration(read, adc), what="TR")),
        )
    return write_checked(seq, path)


def spoke_gap(angles, n):
    """Closed form for spokes of n samples through the centre at these angles (rad): the largest angle between
    neighbouring directions (every spoke has two, pi apart) x n/2, the first sample of a spoke lying at -(n/2)/FOV.
    Units of 1/FOV."""
    d = np.sort(np.mod(np.r_[angles, np.asarray(angles) + np.pi], 2 * np.pi))
    return float(np.max(np.diff(np.r_[d, d[0] + 2 * np.pi]))) * n / 2


def spiral(
    path,
    n=56,
    fov=0.28,
    arms=8,
    turns=4.0,
    skip=(),
    te=3e-3,
    tr=15e-3,
    flip=20,
    sl=5e-3,
    dwell=2e-6,
    t_read=6e-3,
):
    """2D spiral-out spoiled GRE written by hand. Arm m is the Archimedean spiral k = R s exp(i (2 pi turns s + 2 pi m / arms))
    with R = n / (2 fov); s runs from 0 to 1 as the smooth step 3 x^2 - 2 x^3 of x = t / t_read, so the gradient is 0
    at both ends. On every ray from k = 0 neighbouring turns of all arms together are (n / 2) / (turns x arms) apart,
    in units of 1/FOV. skip: arm numbers left out. TE = excitation centre -> start of the ADC window, where k = 0."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, flip, sl)
    spoil = RFSpoiler()
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    R = n / (2 * fov)
    # centres of the raster intervals
    x = (
        (np.arange(int(round(t_read / sysm.grad_raster_time))) + 0.5)
        * sysm.grad_raster_time
        / t_read
    )
    s_ = 3 * x**2 - 2 * x**3
    ds = 6 * x * (1 - x) / t_read
    w = 2 * np.pi * turns * s_
    adc = pp.make_adc(
        int(round(t_read / dwell)), dwell=dwell, delay=sysm.adc_dead_time, system=sysm
    )
    d = fill_delay(te, (exc - rf_center_time(rf)) + tpre + adc.delay, what="TE")
    for m in [m for m in range(arms) if m not in skip]:
        ph = spoil.next()
        rf.phase_offset = ph
        adc.phase_offset = ph
        th = w + 2 * np.pi * m / arms
        # dk/dt of the spiral
        gx = pp.make_arbitrary_grad(
            "x", R * ds * (np.cos(th) - w * np.sin(th)), first=0.0, last=0.0, system=sysm
        )
        gy = pp.make_arbitrary_grad(
            "y", R * ds * (np.sin(th) + w * np.cos(th)), first=0.0, last=0.0, system=sysm
        )
        seq.add_block(rf, gz)
        seq.add_block(pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm))
        add_delay(seq, d)
        seq.add_block(gx, gy, adc)
        end = 2 * np.pi * (turns + m / arms)
        ev = [
            pp.make_trapezoid(c, area=-a, duration=1.5e-3, system=sysm)
            for c, a in (("x", R * np.cos(end)), ("y", R * np.sin(end)))
            if abs(a) > 1e-6
        ]
        ev.append(pp.make_trapezoid("z", area=spoiler_area(4, sl), duration=1.5e-3, system=sysm))
        seq.add_block(
            *ev,
            pp.make_delay(fill_delay(tr, exc + tpre + d + pp.calc_duration(gx, adc), what="TR")),
        )
    return write_checked(seq, path)


def ir_gre(
    path,
    n=16,
    fov=0.2,
    tis=(0.05, 0.4),
    te=5e-3,
    period=1.0,
    flip=20,
    sl=5e-3,
    dwell=40e-6,
    ti_from_block_start=False,
    inversion_spoiler=True,
):
    """Inversion-recovery spoiled GRE, one phase-encode line per inversion; TI = inversion centre -> excitation centre."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    inv = pp.make_block_pulse(
        np.pi, duration=1e-3, delay=sysm.rf_dead_time, system=sysm, use="inversion"
    )
    rf, gz, reph = slice_selective_excitation(sysm, flip, sl)
    read, adc, pre = centered_readout(sysm, n, fov, dwell)
    spz = pp.make_trapezoid("z", area=spoiler_area(4, sl), duration=2e-3, system=sysm)
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    dinv = pp.calc_duration(inv)
    for ti in tis:
        for j in range(n):
            ky = (j - n // 2) / fov
            t_used = 0.0
            seq.add_block(inv)
            t_used += dinv
            if inversion_spoiler:
                seq.add_block(spz)
                t_used += pp.calc_duration(spz)
            if ti_from_block_start:
                d = fill_delay(ti, t_used, what="TI")  # wrong: ignores RF centres
            else:
                d = fill_delay(
                    ti,
                    (dinv - rf_center_time(inv)) + (t_used - dinv) + rf_center_time(rf),
                    what="TI",
                )
            add_delay(seq, d)
            t_used += d
            seq.add_block(rf, gz)
            gx = pp.make_trapezoid("x", area=pre, duration=tpre, system=sysm)
            gy = pp.make_trapezoid("y", area=ky, duration=tpre, system=sysm)
            gzr = pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm)
            seq.add_block(gx, gy, gzr)
            d2 = fill_delay(
                te, (exc - rf_center_time(rf)) + tpre + adc_sample_time(adc, n // 2), what="TE"
            )
            add_delay(seq, d2)
            seq.add_block(read, adc)
            used = t_used + exc + tpre + d2 + pp.calc_duration(read, adc)
            seq.add_block(
                spz,
                pp.make_trapezoid("y", area=-ky, duration=2e-3, system=sysm),
                pp.make_delay(fill_delay(period, used, what="inversion period")),
            )
    return write_checked(seq, path)


def bssfp(
    path,
    n=16,
    fov=0.2,
    tr=8e-3,
    flip=40,
    sl=5e-3,
    dwell=20e-6,
    dummies=20,
    balanced=True,
    alternate=True,
    adc_follows_rf=True,
):
    """2D balanced SSFP: zero net area per TR on x, y, z; TE = TR/2; 0/180 RF phase cycling with matching ADC phase."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, flip, sl, duration=1e-3, tbw=2)
    read, adc, pre = centered_readout(sysm, n, fov, dwell)
    exc = pp.calc_duration(rf, gz)
    tpre = 6e-4
    te = tr / 2
    for i, j in enumerate([None] * dummies + list(range(n))):
        ky = 0.0 if j is None else (j - n // 2) / fov
        ph = np.pi * (i % 2) if alternate else 0.0
        rf.phase_offset = ph
        adc.phase_offset = ph if adc_follows_rf else 0.0
        seq.add_block(rf, gz)
        seq.add_block(
            pp.make_trapezoid("x", area=pre, duration=tpre, system=sysm),
            pp.make_trapezoid("y", area=ky, duration=tpre, system=sysm),
            pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm),
        )
        d1 = fill_delay(
            te, (exc - rf_center_time(rf)) + tpre + adc_sample_time(adc, n // 2), what="TE"
        )
        add_delay(seq, d1)
        seq.add_block(read, adc) if j is not None else seq.add_block(read)
        rew = [
            pp.make_trapezoid("x", area=-(pre + read.area), duration=tpre, system=sysm),
            pp.make_trapezoid("y", area=-ky, duration=tpre, system=sysm),
        ]
        if balanced:
            rew.append(pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm))
        used = exc + tpre + d1 + pp.calc_duration(read) + tpre
        seq.add_block(*rew)
        d2 = fill_delay(tr, used, what="TR")
        add_delay(seq, d2)
    return write_checked(seq, path)


def spin_echo(
    path,
    n=16,
    fov=0.2,
    te=30e-3,
    tr=0.3,
    sl=5e-3,
    dwell=40e-6,
    cpmg=True,
    refoc_late=0.0,
    crush_post_scale=1.0,
    refocus_flip=180.0,
    z_lobe_cycles=0.0,
):
    """2D spin echo: 90 (phase 0) -> crushed slice-selective 180 at TE/2 (phase 90 for CPMG) -> echo at TE.
    Planted errors: refoc_late (s) moves the refocusing pulse and keeps the readout; crush_post_scale scales the crusher
    after the pulse; refocus_flip its flip angle (deg). z_lobe_cycles adds one equal z lobe (cycles per slice) on each side of
    the crushers, as a diffusion pair on z does (not an error)."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, 90, sl)
    rf180, gz180, _ = pp.make_sinc_pulse(
        np.deg2rad(refocus_flip),
        duration=2e-3,
        slice_thickness=sl,
        apodization=0.5,
        time_bw_product=4,
        system=sysm,
        return_gz=True,
        delay=sysm.rf_dead_time,
        use="refocusing",
        phase_offset=np.pi / 2 if cpmg else 0.0,
    )
    read, adc, pre = centered_readout(sysm, n, fov, dwell)
    crush = pp.make_trapezoid("z", area=spoiler_area(2, sl), duration=1e-3, system=sysm)
    crush2 = pp.make_trapezoid(
        "z", area=spoiler_area(2, sl) * crush_post_scale, duration=1e-3, system=sysm
    )
    lobe = (
        pp.make_trapezoid("z", area=spoiler_area(z_lobe_cycles, sl), duration=4e-3, system=sysm)
        if z_lobe_cycles
        else None
    )
    tl = pp.calc_duration(lobe) if lobe else 0.0
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    dref = pp.calc_duration(rf180, gz180)
    for j in range(n):
        ky = (j - n // 2) / fov
        seq.add_block(rf, gz)
        seq.add_block(pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm))
        if lobe:
            seq.add_block(lobe)
        d1 = fill_delay(
            te / 2 + refoc_late,
            (exc - rf_center_time(rf))
            + tpre
            + tl
            + pp.calc_duration(crush)
            + rf_center_time(rf180),
            what="TE/2",
        )
        add_delay(seq, d1)
        seq.add_block(crush)
        seq.add_block(rf180, gz180)
        seq.add_block(crush2)
        if lobe:
            seq.add_block(lobe)
        seq.add_block(
            pp.make_trapezoid("x", area=pre, duration=tpre, system=sysm),
            pp.make_trapezoid("y", area=ky, duration=tpre, system=sysm),
        )
        d2 = fill_delay(
            te / 2 - refoc_late,
            (dref - rf_center_time(rf180))
            + pp.calc_duration(crush)
            + tl
            + tpre
            + adc_sample_time(adc, n // 2),
            what="TE/2 after refocusing",
        )
        add_delay(seq, d2)
        seq.add_block(read, adc)
        used = (
            exc
            + tpre
            + d1
            + 2 * pp.calc_duration(crush)
            + 2 * tl
            + dref
            + tpre
            + d2
            + pp.calc_duration(read, adc)
        )
        seq.add_block(
            pp.make_trapezoid("z", area=spoiler_area(4, sl), duration=2e-3, system=sysm),
            pp.make_delay(fill_delay(tr, used, what="TR")),
        )
    return write_checked(seq, path)


def cpmg(
    path,
    n_echo=8,
    esp=12e-3,
    crusher_area=1000.0,
    rf_dur=0.5e-3,
    crusher_dur=1.6e-3,
    ramp=None,
    n_samples=16,
    dwell=20e-6,
    echo_at_window_centre=False,
    crusher_after=True,
):
    """Non-selective CPMG: hard 90 (phase 0), n_echo hard 180s (phase 90) at ESP/2 + (n-1) ESP, one ADC per echo,
    equal z crushers (area in cycles/m) on both sides of every refocusing pulse. The echo falls on the centre of sample
    n_samples//2, half a dwell after the centre of the ADC window, or on the centre of the window (echo_at_window_centre).
    Planted error: crusher_after=False plays a delay of the same duration in place of the crusher after every pulse."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    ex = pp.make_block_pulse(
        np.pi / 2, duration=rf_dur, delay=sysm.rf_dead_time, system=sysm, use="excitation"
    )
    rf = pp.make_block_pulse(
        np.pi,
        duration=rf_dur,
        delay=sysm.rf_dead_time,
        phase_offset=np.pi / 2,
        system=sysm,
        use="refocusing",
    )
    kw = dict(rise_time=ramp, fall_time=ramp) if ramp else {}
    cr = pp.make_trapezoid("z", area=crusher_area, duration=crusher_dur, system=sysm, **kw)
    adc = pp.make_adc(n_samples, dwell=dwell, delay=sysm.adc_dead_time, system=sysm)
    seq.add_block(ex)
    t_exc_c = rf_center_time(ex)
    dex = pp.calc_duration(ex)
    drf = pp.calc_duration(rf)
    c_rf = rf_center_time(rf)
    d1 = fill_delay(esp / 2, (dex - t_exc_c) + pp.calc_duration(cr) + c_rf, what="ESP/2")
    seq.add_block(pp.make_delay(d1))
    for k in range(n_echo):
        seq.add_block(cr)
        seq.add_block(rf)
        seq.add_block(cr if crusher_after else pp.make_delay(pp.calc_duration(cr)))
        half = (
            adc.delay + n_samples * dwell / 2
            if echo_at_window_centre
            else adc_sample_time(adc, n_samples // 2)
        )
        d2 = fill_delay(esp / 2, (drf - c_rf) + pp.calc_duration(cr) + half, what="to echo")
        add_delay(seq, d2)
        seq.add_block(adc)
        if k < n_echo - 1:
            d3 = fill_delay(
                esp / 2,
                (pp.calc_duration(adc) - half) + pp.calc_duration(cr) + c_rf,
                what="echo to next refocusing",
            )
            add_delay(seq, d3)
    seq.add_block(pp.make_delay(0.1))
    return write_checked(seq, path)


def epi(
    path,
    n=16,
    fov=0.22,
    dwell=10e-6,
    te=0.02,
    odd_adc_shift=0.0,
    oversample=1,
    extra=0,
    exact_te=True,
):
    """Single-shot gradient-echo EPI from add_epi_readout. exact_te: split_interval puts the sub-raster remainder of
    TE into the RF delay; exact_te=False rounds the TE delay to the block raster only (up to 5 us off).
    odd_adc_shift (s): a train built here from trapezoids with the ADC of the reversed lines delayed by that time."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, 90, 5e-3)
    gzr = pp.make_trapezoid("z", area=reph, system=sysm)
    probe = add_epi_readout(
        pp.Sequence(sysm),
        sysm,
        n,
        n,
        fov,
        dwell,
        extra_blocks=[gzr],
        oversample=oversample,
        extra=extra,
    )
    fixed = (pp.calc_duration(rf, gz) - rf_center_time(rf)) + probe["t_k0"]
    if exact_te:
        d, sh = split_interval(te, fixed, sysm)
        if sh:
            rf, gz, reph = slice_selective_excitation(sysm, 90, 5e-3, center_shift=sh)
            gzr = pp.make_trapezoid("z", area=reph, system=sysm)
    else:
        d = fill_delay(te, fixed, what="TE")
    seq.add_block(rf, gz)
    add_delay(seq, d)
    if not odd_adc_shift:
        info = add_epi_readout(
            seq, sysm, n, n, fov, dwell, extra_blocks=[gzr], oversample=oversample, extra=extra
        )
    else:  # broken variant: ADC delayed on reversed lines only
        info = probe
        r = sysm.grad_raster_time
        g = 1.0 / (fov * dwell)
        blip = pp.make_trapezoid("y", area=1 / fov, system=sysm)
        ramp = max(
            np.ceil(pp.calc_duration(blip) / r - 1e-9) * r,
            pp.make_trapezoid("x", amplitude=g, flat_time=n * dwell, system=sysm).rise_time,
        )
        read = pp.make_trapezoid(
            "x", amplitude=g, flat_time=n * dwell, rise_time=ramp, fall_time=ramp, system=sysm
        )
        adc = pp.make_adc(n, dwell=dwell, delay=read.rise_time, system=sysm)
        pre = -(read.area - read.flat_area) / 2 - (n // 2 + 0.5) / fov
        seq.add_block(
            pp.make_trapezoid("x", area=pre, system=sysm),
            pp.make_trapezoid("y", area=-(n // 2) / fov, system=sysm),
            gzr,
        )
        blip.delay = read.rise_time + read.flat_time
        adc_odd = pp.make_adc(n, dwell=dwell, delay=adc.delay + odd_adc_shift, system=sysm)
        for j in range(n):
            ev = [read if j % 2 == 0 else pp.scale_grad(read, -1), adc if j % 2 == 0 else adc_odd]
            seq.add_block(*(ev + ([blip] if j < n - 1 else [])))
    return write_checked(seq, path), info


def gre_line(path, n=14, fov=0.23, dwell=16e-6, te=5.0037e-3, oversample=1, extra=0, shift=True):
    """One Cartesian line per excitation with centered_readout: adc_shift puts the k = 0 sample on a sub-raster TE."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf, gz, reph = slice_selective_excitation(sysm, 12, 5e-3)
    adc0 = centered_readout(sysm, n, fov, dwell, oversample=oversample, extra=extra)[1]
    c = extra + oversample * (n // 2)
    exc = pp.calc_duration(rf, gz)
    tpre = 1e-3
    fixed = (exc - rf_center_time(rf)) + tpre + adc_sample_time(adc0, c)
    d = fill_delay(te, fixed, what="TE")
    sh = round((te - fixed - d) / 1e-6) * 1e-6 if shift else 0.0
    if sh < 0:
        d -= 1e-5
        sh += 1e-5
    read, adc, pre = centered_readout(
        sysm, n, fov, dwell, oversample=oversample, extra=extra, adc_shift=sh
    )
    for j in range(n):
        seq.add_block(rf, gz)
        seq.add_block(
            pp.make_trapezoid("x", area=pre, duration=tpre, system=sysm),
            pp.make_trapezoid("y", area=(j - n // 2) / fov, duration=tpre, system=sysm),
            pp.make_trapezoid("z", area=reph, duration=tpre, system=sysm),
        )
        add_delay(seq, d)
        seq.add_block(read, adc)
        seq.add_block(pp.make_delay(5e-3))
    return write_checked(seq, path)


def half_pulse(path, on_plateau=True, ramp=1e-4, flat=4e-4, g=1e5):
    """Sinc truncated at its maximum, which is the RF centre. on_plateau=False: RF continues over the ramp-down (gradient 0 at centre)."""
    sysm = make_system()
    seq = pp.Sequence(sysm)
    dt = sysm.rf_raster_time
    dur = flat if on_plateau else flat + ramp
    n = int(round(dur / dt))
    t = (np.arange(n) + 0.5) * dt
    gt = np.where(t < flat, g, g * (dur - t) / ramp) if not on_plateau else np.full(n, g)
    sig = np.sinc(np.linspace(-2, 0, n)) * gt / g
    rf = pp.make_arbitrary_rf(
        sig, flip_angle=np.deg2rad(30), delay=ramp, system=sysm, center=dur, use="excitation"
    )
    gz = pp.make_extended_trapezoid(
        "z",
        amplitudes=np.array([0, g, g, 0]),
        times=np.array([0, ramp, ramp + flat, 2 * ramp + flat]),
        system=sysm,
    )
    for _ in range(2):
        seq.add_block(rf, gz)
        if on_plateau:
            seq.add_block(pp.make_trapezoid("z", area=-g * ramp / 2, system=sysm))
        seq.add_block(pp.make_delay(2e-3))
    seq.write(path)
    return path


def raster_file(path, raster, rise=None, tr=4e-3, first=None, gap=0.0, adc_late=0.0):
    """Three hard excitations tr apart, each followed by an x trapezoid with an ADC, written by pypulseq on a system whose
    block and gradient raster times are both `raster` (s). rise (s): ramp time of the trapezoid; a value off the raster is
    the planted error. first (Hz/m): instead of the trapezoid, an arbitrary gradient that starts at this value after a
    block without gradient and falls to 0 in a straight line. gap (s): a delay block between the pulse and the readout;
    adc_late (s): the ADC starts this long after the ramp. Measured TE = 200 us + gap + rise + adc_late."""
    sysm = pp.Opts(
        max_grad=80,
        grad_unit="mT/m",
        max_slew=250,
        slew_unit="T/m/s",
        grad_raster_time=raster,
        block_duration_raster=raster,
    )
    seq = pp.Sequence(sysm)
    rf = pp.make_block_pulse(np.deg2rad(30), duration=400e-6, system=sysm, use="excitation")
    flat = 640e-6
    if first is None:
        ev = [
            pp.make_trapezoid(
                "x", amplitude=5e4, rise_time=rise, flat_time=flat, fall_time=rise, system=sysm
            ),
            pp.make_adc(16, dwell=flat / 16, delay=rise + adc_late, system=sysm),
        ]
    else:
        n = int(round(flat / raster))
        ev = [
            pp.make_arbitrary_grad(
                "x", first * (1 - (np.arange(n) + 0.5) / n), first=first, last=0.0, system=sysm
            )
        ]
    for _ in range(3):
        seq.add_block(rf)
        if gap:
            seq.add_block(pp.make_delay(gap))
        seq.add_block(*ev)
        seq.add_block(pp.make_delay(tr - pp.calc_duration(rf) - gap - pp.calc_duration(*ev)))
    seq.write(path)
    return path


def seq_text_kx(path, times=False):
    """Independent forward calculation from the .seq TEXT (no pypulseq): integrate the exported trapezoids exactly
    from each RF centre and return kx (cycles/m) of each ADC sample; Pulseq places samples half a dwell after the ADC
    delay and one dwell apart. times=True also returns the sample times (s from the start of the file).
    Handles the trapezoid/ADC/RF subset used by the fixtures (kx restarts in every block that holds an RF pulse)."""
    sec = None
    blocks = []
    trap = {}
    adc = {}
    rf = {}
    raster = 1e-5
    for line in open(path):
        line = line.split("#")[0].strip()
        if not line:
            continue
        if line.startswith("["):
            sec = line
            continue
        f = line.split()
        if sec == "[DEFINITIONS]" and f[0] == "BlockDurationRaster":
            raster = float(f[1])
        elif sec == "[BLOCKS]":
            blocks.append([int(v) for v in f])
        elif sec == "[TRAP]":
            trap[int(f[0])] = [float(v) for v in f[1:6]]  # amp Hz/m, rise, flat, fall, delay (us)
        elif sec == "[ADC]":
            adc[int(f[0])] = [float(v) for v in f[1:4]]  # num, dwell (ns), delay (us)
        elif sec == "[RF]":
            rf[int(f[0])] = f

    def area(tr, t):  # area of a trapezoid from its block start to time t (s)
        a, r, fl, fa, de = tr
        r, fl, fa, de = r * 1e-6, fl * 1e-6, fa * 1e-6, de * 1e-6
        u = t - de
        if u <= 0:
            return 0.0
        if u < r:
            return a * u * u / (2 * r)
        if u < r + fl:
            return a * (r / 2 + u - r)
        if u < r + fl + fa:
            v = u - r - fl
            return a * (r / 2 + fl + v - v * v / (2 * fa))
        return a * (r / 2 + fl + fa / 2)

    k = 0.0
    out = []
    tout = []
    t0 = 0.0
    for b in blocks:
        dur = b[1] * raster
        gx = b[3]
        if b[2]:  # an RF pulse (no x gradient in these blocks): kx restarts
            k = 0.0
        if b[6]:
            num, dw, de = adc[b[6]]
            samples = de * 1e-6 + (np.arange(int(num)) + 0.5) * dw * 1e-9
            out.append(np.array([k + (area(trap[gx], t) if gx else 0.0) for t in samples]))
            tout.append(t0 + samples)
        k += area(trap[gx], dur) if gx else 0.0
        t0 += dur
    return (out, tout) if times else out


# ---------------------------------------------------------------------------------------------------------------------
def failed(checks):
    return [c["item"] for c in checks if not c["pass"]]


def warned(checks):
    return [c["item"] for c in checks if c.get("warn")]


def item(checks, start):
    return [c for c in checks if c["item"].startswith(start)][0]


def state(checks, start):
    """(item, 'PASS', 'WARN' or 'FAIL') of every check whose item starts with `start`."""
    return [
        (c["item"], "WARN" if c.get("warn") else "PASS" if c["pass"] else "FAIL")
        for c in checks
        if c["item"].startswith(start)
    ]


def cli(*args, new_process=False):
    """Run `python check_exported_seq.py ARGS`; returns (exit status, stdout lines, stderr). The command line runs in
    this process (the file executed as __main__) unless new_process, which starts a Python of its own."""
    argv = [CHECKER] + [str(a) for a in args]
    if new_process:
        o = subprocess.run([sys.executable, "-I", "-B"] + argv, capture_output=True, text=True)
        return o.returncode, o.stdout.strip().splitlines(), o.stderr
    out, err, old, code = io.StringIO(), io.StringIO(), sys.argv, 0
    try:
        sys.argv = argv
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            runpy.run_path(CHECKER, run_name="__main__")
    except SystemExit as e:
        code = e.code if isinstance(e.code, int) else 0 if e.code is None else 1
    finally:
        sys.argv = old
    return code, out.getvalue().strip().splitlines(), err.getvalue()


TE_ITEM = "realized TE (excitation centre -> k=0 sample) within 1 us"
# without time_tol a timing item that FAILS, or is a WARN under not_required=['time_tol'], names the band: one block raster (10 us)
BAND = " within 10 us (one block raster; no time_tol given)"
WAIVED = " within 10 us (one block raster; time_tol waived)"
TE_BAND = TE_ITEM[: -len(" within 1 us")] + BAND
TR_WHAT = "realized TR (excitation centres)"
HALF = "TE = TR/2"
GRID_ITEM = "every (ky[, kz]) line of the grid acquired"
REACH_ITEM = "k-space reaches (N/2 - 1)/FOV on every matrix axis"
SLICE_ITEM = "through-slice dephasing at the k-centre crossing"
DEAD = dict(rf_dead_time=100e-6, rf_ringdown_time=20e-6, adc_dead_time=10e-6)
SE_ITEM = "spin-echo time (2 x refocusing centre - previous echo) minus k-centre crossing time within 1 us"
ES_ITEM = "echo spacing (time between consecutive echoes of one excitation)"
SPOKE_ITEM = (
    "largest angle between neighbouring spoke directions x reach <= {}/FOV (relative tolerance 1/N)"
)
TURN_ITEM = "largest radial spacing between neighbouring turns of the readout paths on 180 rays from k = 0 <= {}/FOV (relative tolerance 1/N)"
GAP = "largest_gap_between_readout_paths_units_of_1_over_fov"
# every expectation that applies to the gre() fixture with its default arguments (2-D, 12 x 12, 4 preparation excitations)
GRE_FULL = dict(
    te=5e-3,
    tr=12e-3,
    flip=12,
    slice_thickness=4e-3,
    min_slice_signal=0.99,
    rf_spoil=117,
    min_spoil_cycles=2,
    matrix=(12, 12),
    fov=0.3,
    monopolar=True,
    line_repeats=1,
    n_adc=12,
    max_grad=32,
    max_slew=130,
    not_required=["steady_state"],
    **DEAD,
)
# the same for radial() with its default arguments (32 samples, 31 spokes: gap pi/31 x 16 = 1.621/FOV)
RADIAL_FULL = dict(
    te=4e-3,
    tr=10e-3,
    flip=20,
    slice_thickness=5e-3,
    min_slice_signal=0.99,
    rf_spoil=117,
    min_spoil_cycles=2,
    matrix=(32, 32),
    fov=0.2,
    line_repeats=1,
    n_adc=31,
    max_gap=1.7,
    max_grad=32,
    max_slew=130,
    not_required=["steady_state"],
    **DEAD,
)
# for spiral() with its default arguments (8 arms of 4 turns over 56/FOV: spacing 28 / (4 x 8) = 0.875/FOV)
SPIRAL_FULL = dict(RADIAL_FULL, te=3e-3, tr=15e-3, matrix=(56, 56), fov=0.28, n_adc=8, max_gap=1.0)
# for spin_echo() with 4 lines
SE_FULL = dict(
    te=30e-3,
    tr=0.3,
    flip=90,
    refocus_flip=180,
    cpmg=True,
    crusher_range=(600, 1200),
    slice_thickness=5e-3,
    min_slice_signal=0.99,
    min_spoil_cycles=2,
    matrix=(4, 4),
    fov=0.2,
    line_repeats=1,
    max_grad=32,
    max_slew=130,
    **DEAD,
)


# ---------------------------------------------------------------------------------------------------------------------
# tests
def test_families(P):
    rep, ch = measure(
        cartesian_gre(P("gre.seq")),
        te=6e-3,
        tr=20e-3,
        flip=15,
        slice_thickness=5e-3,
        rf_spoil=117,
        min_spoil_cycles=2,
        matrix=(32, 32),
        fov=0.2,
        monopolar=True,
        max_grad=32,
        max_slew=130,
    )
    assert not failed(ch), failed(ch)
    assert rep["rf_roles"] == {"excitation": 42, "inversion": 0, "refocusing": 0}, rep["rf_roles"]
    assert rep["excitations_before_first_adc"] == 10
    print(
        "spoiled GRE: TE",
        rep["te_ms"],
        "TR",
        rep["tr_ms"],
        "z spoil cyc/slice",
        round(rep["post_readout_z_spoiler_cycles_per_slice_min"], 2),
    )
    rep, ch = measure(
        ir_gre(P("ir.seq")),
        ti=[0.05, 0.4],
        te=5e-3,
        flip=20,
        slice_thickness=5e-3,
        min_inversion_spoil_cycles=2,
        min_spoil_cycles=2,
        matrix=(16, 16),
        fov=0.2,
    )
    assert not failed(ch), failed(ch)
    assert rep["rf_roles"]["inversion"] == 32 and rep["rf_roles"]["excitation"] == 32, rep[
        "rf_roles"
    ]
    print(
        "IR-GRE: TI",
        rep["ti_ms"],
        "inversion spoiler cyc/slice",
        round(rep["post_inversion_z_spoiler_cycles_per_slice_min"], 2),
    )
    rep, ch = measure(
        ir_gre(P("ir_bad.seq"), ti_from_block_start=True, inversion_spoiler=False),
        ti=[0.05, 0.4],
        min_inversion_spoil_cycles=2,
        slice_thickness=5e-3,
    )
    assert set(failed(ch)) == {
        "realized TI (inversion centre -> excitation centre)" + BAND,
        "post-inversion z spoiler (cycles per slice)",
    }, failed(ch)
    # fallback role detection without rf.use
    path = ir_gre(P("ir_nouse.seq"))
    txt = open(path).read().replace(" i\n", " u\n")
    open(path, "w").write(txt)
    rep, ch = measure(path, ti=[0.05, 0.4])
    assert rep["rf_roles"]["inversion"] == 32 and not failed(ch), (rep["rf_roles"], failed(ch))
    rep, ch = measure(
        bssfp(P("ssfp.seq")),
        tr=8e-3,
        flip=40,
        balanced=True,
        rf_phase_cycle=180,
        te_half_tr=True,
        matrix=(16, 16),
        fov=0.2,
        max_grad=32,
        max_slew=130,
    )
    assert not failed(ch), failed(ch)
    print(
        "bSSFP: net area/TR",
        rep["net_area_per_tr_cycles_m_max_abs"],
        "TE",
        rep["te_ms"],
        "TR",
        rep["tr_ms"],
        "dummies",
        rep["excitations_before_first_adc"],
    )
    rep, ch = measure(bssfp(P("ssfp_unbal.seq"), balanced=False), balanced=True)
    assert failed(ch) == ["balanced: zero net gradient area per TR on every axis"], failed(ch)
    rep, ch = measure(bssfp(P("ssfp_adc.seq"), adc_follows_rf=False), rf_phase_cycle=180)
    assert failed(ch) == ["ADC phase equals the phase of its own excitation"], failed(ch)
    rep, ch = measure(bssfp(P("ssfp_nocyc.seq"), alternate=False), rf_phase_cycle=180)
    assert "RF phase cycling increment" in failed(ch), failed(ch)
    rep, ch = measure(
        spin_echo(P("se.seq")),
        te=30e-3,
        tr=0.3,
        cpmg=True,
        slice_thickness=5e-3,
        matrix=(16, 16),
        fov=0.2,
    )
    assert not failed(ch), failed(ch)
    assert (
        rep["rf_roles"]["refocusing"] == 16
        and abs(rep["refocusing_after_excitation_ms"][0] - 15) < 1e-3
    ), rep
    print(
        "spin echo: TE",
        rep["te_ms"],
        "refocusing at",
        rep["refocusing_after_excitation_ms"],
        "ms, phase",
        rep["refocusing_minus_excitation_phase_deg"],
    )
    rep, ch = measure(spin_echo(P("se_bad.seq"), cpmg=False), cpmg=True)
    assert failed(ch) == ["CPMG: refocusing phase = excitation phase +/- 90 deg"], failed(ch)


def test_crushers_and_safety(P):
    rep, ch = measure(
        cpmg(P("cpmg.seq")),
        cpmg=True,
        crusher_range=(600, 1500),
        safety=True,
        pns_rheobase=60,
        pns_chronaxie=0.4e-3,
        b1rms_max=5.0,
        grms_max=35,
        pns_max=0.9,
    )
    assert not failed(ch), failed(ch)
    cm = rep["crusher_moment_cycles_m"]
    assert (
        all(abs(v - 1000) < 1 for v in cm["before_refocusing"] + cm["after_refocusing"])
        and cm["max_relative_mismatch"] < 1e-3
    ), cm
    # analytic B1 rms: block pulses of amplitude flip/(2 pi gamma d)
    tot = rep["duration_s"]
    b90 = 0.25 / 0.5e-3 / G
    b180 = 0.5 / 0.5e-3 / G
    b1rms = np.sqrt((b90**2 + 8 * b180**2) * 0.5e-3 / tot) * 1e6
    assert (
        abs(rep["b1_rms_whole_file_uT"] - b1rms) < 1e-3 * b1rms
        and abs(rep["b1_peak_whole_file_uT"] - b180 * 1e6) < 1e-6
    ), (rep["b1_rms_whole_file_uT"], b1rms)
    # analytic ramp PNS fraction of the crusher trapezoid: P = dG / (rheobase (rise time + chronaxie))
    cr = pp.make_trapezoid("z", area=1000.0, duration=1.6e-3, system=make_system())
    p_exp = cr.amplitude / G / (60 * (cr.rise_time + 0.4e-3))
    assert abs(max(rep["pns_max_fraction_per_axis"]) - p_exp) < 1e-4, (
        rep["pns_max_fraction_per_axis"],
        p_exp,
    )
    print(
        "CPMG crushers %.1f cycles/m both sides; B1rms %.3f uT (analytic %.3f), peak %.2f uT; ramp PNS %.4f (analytic %.4f)"
        % (
            cm["before_refocusing"][0],
            rep["b1_rms_whole_file_uT"],
            b1rms,
            rep["b1_peak_whole_file_uT"],
            max(rep["pns_max_fraction_per_axis"]),
            p_exp,
        )
    )
    # gradient passed in T/m where Pulseq expects Hz/m: moments near 1e-5 cycles/m
    rep, ch = measure(
        cpmg(P("cpmg_units.seq"), crusher_area=1000.0 / G), cpmg=True, crusher_range=(600, 1500)
    )
    assert failed(ch) == [c["item"] for c in ch if c["item"].startswith("spin-echo crusher")], (
        failed(ch)
    )
    # designed exactly at the lower limit: flagged as a margin warning
    rep, ch = measure(
        cpmg(P("cpmg_edge.seq"), crusher_area=600.0), cpmg=True, crusher_range=(600, 1500)
    )
    assert rep.get("margin_warnings"), rep.get("crusher_moment_cycles_m")


def test_crushers_before_the_pulses_only(P):
    """No z gradient plays after the last refocusing pulse: the moment after every pulse is 0 and the item FAILS."""
    rep, ch = measure(
        cpmg(
            P("cpmg_before_only.seq"), n_echo=2, esp=16e-3, crusher_area=650.0, crusher_after=False
        ),
        cpmg=True,
        crusher_range=(600, 1500),
    )
    cm = rep["crusher_moment_cycles_m"]
    assert failed(ch) == [item(ch, "spin-echo crusher")["item"]], failed(ch)
    assert (
        all(abs(v - 650) < 1 for v in cm["before_refocusing"])
        and cm["after_refocusing"] == [0.0, 0.0]
        and "nearest_lobes" not in cm
    ), cm
    print(
        "CPMG with crushers before the pulses only: %.1f cycles/m before, %.1f after; the crusher item FAILS"
        % (cm["before_refocusing"][0], cm["after_refocusing"][1])
    )


def test_epi(P):
    p, info = epi(P("epi.seq"))
    rep, checks = measure(
        p,
        te=0.02,
        matrix=(16, 16),
        fov=0.22,
        epi=True,
        echo_spacing=info["line_period"] + 1e-9,
        max_grad=32,
        max_slew=130,
        slice_thickness=5e-3,
    )
    assert all(c["pass"] for c in checks), [c for c in checks if not c["pass"]]
    assert len(rep["te_ms"]) == 1 and abs(rep["te_ms"][0] - 20.0) < 1e-3, rep["te_ms"]
    rep2, _ = measure(p, te=0.02, matrix=(16, 16), fov=0.22)
    assert len(rep2["te_ms"]) == 16  # without --epi every line counts as an echo
    print(
        f"EPI: TE {rep['te_ms']} ms at the kx = ky = 0 sample (split_interval), echo spacing {rep['echo_spacing_ms']} ms, kx grid exact on both parities"
    )
    p0, _ = epi(P("epi_rounded.seq"), exact_te=False)
    rep0, ch0 = measure(p0, te=0.02, epi=True, time_tol=1e-6)
    assert failed(ch0) == [TE_ITEM], ch0
    print(
        f"EPI with the TE delay rounded to the block raster: TE {rep0['te_ms']} ms FAILS a given 1 us tolerance"
    )
    p, info = epi(P("epi_bad.seq"), odd_adc_shift=10e-6)
    rep, checks = measure(p, te=0.02, matrix=(16, 16), fov=0.22, epi=True)
    kx = item(checks, "Cartesian kx")
    par = rep["kx_grid_max_err_by_line_parity"]
    assert not kx["pass"] and par["even"] < 0.01 and par["odd"] > 1, par
    print(f"EPI with a mis-timed ADC on reversed lines: kx FAIL, error only on odd lines {par}")
    # interval coverage. Exactly n samples put the end samples on the interval ends (knife edge): FAIL.
    n, fov = 20, 0.205
    pe, _ = epi(P("epi_exact.seq"), n=n, fov=fov, dwell=4e-6, te=0.027)
    rep, checks = measure(
        pe, te=0.027, matrix=(n, n), fov=fov, epi=True, kx_cover=(-n // 2, n - n // 2 - 1)
    )
    cov = item(checks, "readout coverage")
    assert not cov["pass"], cov
    print(
        "EPI with exactly n samples per line: coverage FAIL (margins %.2g/%.2g of 1/fov, gap %.6f)"
        % (
            rep["kx_coverage_units_of_1_over_fov"]["min_margin_below_lo"],
            rep["kx_coverage_units_of_1_over_fov"]["min_margin_above_hi"],
            rep["kx_coverage_units_of_1_over_fov"]["max_gap"],
        )
    )
    po, info = epi(P("epi_os.seq"), n=n, fov=fov, dwell=2e-6, te=0.027, oversample=2, extra=1)
    rep, checks = measure(
        po,
        te=0.027,
        matrix=(n, n),
        fov=fov,
        epi=True,
        kx_cover=(-n // 2, n - n // 2 - 1),
        line_repeats=1,
        n_adc=n,
        echo_spacing=info["line_period"] + 1e-9,
        max_grad=36,
        max_slew=140,
    )
    assert all(c["pass"] for c in checks), [c for c in checks if not c["pass"]]
    kc = rep["kx_coverage_units_of_1_over_fov"]
    assert (
        kc["min_margin_below_lo"] > 0.4 and kc["min_margin_above_hi"] > 0.4 and kc["max_gap"] < 0.51
    ), kc
    # independent forward calculation from the .seq text equals the documented grid on both parities
    N, c, c_odd = info["n_samples"], info["k0_index_even"], info["k0_index_odd"]
    u = np.arange(N)
    kx_txt = seq_text_kx(po)
    assert len(kx_txt) == n
    for j, kk in enumerate(kx_txt):
        want = (u - c) / (2 * fov) if j % 2 == 0 else (c_odd - u) / (2 * fov)
        assert np.max(abs(kk - want)) < 2e-3, (j, np.max(abs(kk - want)))
    s_ = pp.Sequence()
    s_.read(po)
    kall = np.asarray(s_.calculate_kspace()[0]).T
    kpp = kall[:, 0].reshape(n, N)
    assert np.max(abs(kpp - np.array(kx_txt))) < 2e-3
    # kspace_grid keeps the samples on the 1/fov grid and drops the half-step and end samples
    kk3 = kall.reshape(n, N, 3)
    sig = np.exp(-2j * np.pi * (kk3[..., 0] * 0.013 - kk3[..., 1] * 0.021))
    gr = kspace_grid(sig, kk3, fov, (n, n), drop_off_grid=True)[0]
    img = np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(gr)))
    iy, ix = np.unravel_index(np.argmax(abs(img)), img.shape)
    assert (
        abs((ix - n // 2) * fov / n - 0.013) <= fov / n / 2 + 1e-9
        and abs((iy - n // 2) * fov / n + 0.021) <= fov / n / 2 + 1e-9
    ), (ix, iy)
    print(
        f"EPI oversampled 2x with extra samples beyond each end: coverage PASS (margins {kc['min_margin_below_lo']:.2f}/{kc['min_margin_above_hi']:.2f} of 1/fov, "
        f"gap {kc['max_gap']:.3f}); .seq-text integration equals the documented grid on both parities; kspace_grid(drop_off_grid=True) places a point source"
    )


def test_lines_and_continuity(P):
    rep, ch = measure(
        cartesian_gre(P("g.seq"), n=12, dummies=3),
        matrix=(12, 12),
        fov=0.2,
        line_repeats=1,
        n_adc=12,
    )
    assert not failed(ch), failed(ch)
    assert rep["excitations_with_adc"] == 12 and rep["excitations_without_adc"] == 3, rep
    rep, ch = measure(
        cartesian_gre(P("g_dummy_adc.seq"), n=12, dummies=3, dummy_adc=True),
        matrix=(12, 12),
        fov=0.2,
        line_repeats=1,
        n_adc=12,
    )
    assert set(failed(ch)) == {
        "every line acquired exactly 1 time(s) (an ADC in a dummy repetition adds an acquisition)",
        "number of ADC events = 12",
    }, failed(ch)
    print(
        "dummy repetitions with an ADC: line-count and ADC-count checks FAIL",
        rep["line_acquisitions"],
    )
    sysm = make_system()
    T = 0.8e-3
    r = sysm.grad_raster_time
    t = (np.arange(int(round(T / r))) + 0.5) * r
    for name, wave, kw, nbad in [
        ("jump", 20e3 * np.cos(np.pi * t / (2 * T)), {}, 1),
        ("smooth", 20e3 * np.sin(np.pi * t / T), dict(first=0.0, last=0.0), 0),
    ]:
        seq = pp.Sequence(sysm)
        seq.add_block(pp.make_delay(1e-3))
        g = pp.make_arbitrary_grad("x", wave, system=sysm, **kw)
        seq.add_block(g)
        seq.add_block(pp.make_delay(1e-3))
        p = P(name + ".seq")
        seq.write(p)
        rep, ch = measure(p, max_slew=140)
        jumps = rep["gradient_jumps_per_axis"][0]
        assert (jumps > 0) == (nbad > 0), (
            name,
            rep["gradient_jumps_per_axis"],
            rep["gradient_jump_examples"],
        )


def test_readout_shift_dead_time_half_pulse(P):
    rep, ch = measure(gre_line(P("a.seq")), te=5.0037e-3, matrix=(14, 14), fov=0.23, line_repeats=1)
    assert not failed(ch) and not warned(ch), (failed(ch), warned(ch))
    rep, ch = measure(gre_line(P("b.seq"), shift=False), te=5.0037e-3, time_tol=1e-6)
    assert failed(ch) == [TE_ITEM], failed(ch)
    rep, ch = measure(
        gre_line(P("c.seq"), dwell=10e-6, oversample=2, extra=1),
        te=5.0037e-3,
        matrix=(14, 14),
        fov=0.23,
        kx_cover=(-7, 6),
        line_repeats=1,
    )
    assert not failed(ch), failed(ch)
    print(
        "centered_readout: adc_shift puts the k = 0 sample on a sub-raster TE (grid exact); oversampled extended line covers with margin",
        rep["kx_coverage_units_of_1_over_fov"],
    )
    sysm = make_system()
    seq = pp.Sequence(sysm)
    rf = pp.make_block_pulse(np.pi / 6, duration=0.3e-3, delay=sysm.rf_dead_time, system=sysm)
    for adc_delay in (sysm.adc_dead_time, 0.0):
        seq.add_block(rf)
        seq.add_block(pp.make_adc(40, dwell=6.5e-6, delay=adc_delay), pp.make_delay(0.3e-3))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = P("dead.seq")
        seq.write(p)
    rep, ch = measure(
        p,
        rf_dead_time=sysm.rf_dead_time,
        rf_ringdown_time=sysm.rf_ringdown_time,
        adc_dead_time=sysm.adc_dead_time,
    )
    dt = item(ch, "RF and ADC events keep")
    assert (
        not dt["pass"] and dt["detail"]["count"] == 1 and "ADC delay" in dt["detail"]["first"][0]
    ), dt
    print(
        "ADC without its dead time after the block start: dead-time check FAIL",
        dt["detail"]["first"],
    )
    name = "selective RF pulses peak under their slice-select gradient (gradient at the RF centre >= 10% of its maximum during the pulse)"
    rep, ch = measure(half_pulse(P("hp.seq")))
    assert name not in failed(ch) and rep["rf_centre_slice_gradient_fraction_min"] > 0.9, (
        failed(ch),
        rep["rf_centre_slice_gradient_fraction_min"],
    )
    rep, ch = measure(half_pulse(P("hp_ramp.seq"), on_plateau=False))
    assert name in failed(ch), (failed(ch), rep["rf_centre_slice_gradient_fraction_min"])


def test_timing_levels(P):
    """Timing without time_tol: PASS within 1 us, FAIL beyond one block raster, in between no verdict (NOT CHECKED time_tol,
    INCOMPLETE, exit 2 under --strict). With time_tol: PASS or FAIL. not_required=['time_tol']: a WARN and a PASS verdict."""
    # a 5 s TR 10 us off the request, no tolerance: no TR item of any kind (the band does not grow with TR)
    p = spin_echo(P("se5s.seq"), n=4, tr=5.0)
    rep, ch = measure(p, tr=5.0 + 10e-6)
    tr_items = state(ch, TR_WHAT)
    assert not tr_items and "time_tol" in rep["not_checked"], (
        "a 5 s TR 10 us off the request, no time_tol",
        tr_items,
        rep["not_checked"],
    )
    assert rep["timing_within_raster_band"] == [
        "TR differs from the request by 10.0 us, within one block raster (10 us)"
    ], rep["timing_within_raster_band"]
    others = [n for n in rep["not_checked"] if n != "time_tol"]
    code, out, _ = cli(p, "--tr", 5.0 + 10e-6, "--not-required", *others, "--strict")
    assert (
        code == 2
        and out[-1].startswith("INCOMPLETE: time_tol ")
        and not [l for l in out if l.startswith("VERDICT: PASS")]
    ), (code, out[-1])
    # |measured - requested| against the tolerance itself
    assert failed(measure(p, tr=5.0 + 5e-6, time_tol=1e-6)[1]) == [TR_WHAT + " within 1 us"]
    assert failed(measure(p, tr=5.0 + 15e-6)[1]) == [TR_WHAT + BAND]  # beyond one block raster
    rep, ch = measure(p, tr=5.0)
    assert (
        item(ch, TR_WHAT)["pass"]
        and "time_tol" not in rep["not_checked"]
        and "time_tol" not in measure(p)[0]["not_checked"]
    )
    # the gre() fixture with every other expectation given. On time: PASS without a tolerance, nothing open
    json.dump(GRE_FULL, open(P("full.json"), "w"))
    spec = P("full.json")
    rep, ch = measure(gre(P("g_ok.seq")), **GRE_FULL)
    assert (
        not failed(ch)
        and not warned(ch)
        and rep["not_checked"] == []
        and item(ch, "realized TE")["item"] == TE_ITEM
    ), (failed(ch), warned(ch), rep["not_checked"])
    # 5 us off (k = 0 sample 195 us into the ADC: fill_delay leaves 5 us) and 10 us off (built for 5.01 ms, 5 ms requested)
    for p, dev in (
        (gre(P("g30.seq"), dwell=30e-6), 5.0),
        (gre(P("g_10.seq"), te=5e-3 + 10e-6), 10.0),
    ):
        text = f"TE differs from the request by {dev:.1f} us, within one block raster (10 us)"
        rep, ch = measure(p, **GRE_FULL)
        assert (
            rep["not_checked"] == ["time_tol"]
            and rep["timing_within_raster_band"] == [text]
            and not failed(ch)
            and not warned(ch)
            and not [c for c in ch if c["item"].startswith("realized TE")]
        ), (dev, rep["not_checked"], failed(ch), warned(ch))
        code, out, _ = cli(p, "--spec", spec, "--strict")
        assert (
            code == 2
            and out[-1].startswith("INCOMPLETE: time_tol ")
            and f"NOT CHECKED time_tol: {text}: give --time-tol, the timing tolerance of the request"
            in out
            and not [l for l in out if l.startswith(("VERDICT", "FAIL", "WARN"))]
        ), (dev, code, out[-3:])
        code, out, _ = cli(p, "--spec", spec, "--strict", "--time-tol", 1e-6)
        bad = [l for l in out if l.startswith("FAIL ")]
        assert (
            code == 1
            and out[-1].startswith("VERDICT: FAIL")
            and len(bad) == 1
            and bad[0].startswith("FAIL " + TE_ITEM + ":")
        ), (dev, code, bad, out[-1])
        code, out, _ = cli(p, "--spec", spec, "--strict", "--time-tol", (dev + 1) * 1e-6)
        assert (
            code == 0
            and out[-1].startswith("VERDICT: PASS")
            and any(
                l.startswith(
                    f"PASS realized TE (excitation centre -> k=0 sample) within {dev + 1:g} us:"
                )
                for l in out
            )
            and not [l for l in out if l.startswith(("WARN", "FAIL"))]
        ), (dev, code, out[-1])
        code, out, _ = cli(
            p, "--spec", spec, "--strict", "--not-required", "steady_state", "time_tol"
        )
        w = [l for l in out if l.startswith("WARN ")]
        assert (
            code == 0
            and out[-1].startswith("VERDICT: PASS")
            and "; 1 WARN; " in out[-1]
            and len(w) == 1
            and w[0].startswith("WARN " + TE_BAND.replace(BAND, WAIVED) + ":")
            and f"differs by {dev:.1f} us" in w[0]
            and any(l.startswith("NOT CHECKED time_tol (waived") for l in out)
        ), (dev, code, w, out[-1])
    # beyond one block raster: FAIL, and the name states the band; a given tolerance is the only one
    p = P("g_ok.seq")
    assert failed(measure(gre(P("g_te.seq"), te_scale=1.1), te=5e-3)[1]) == [TE_BAND] and failed(
        measure(p, te=5e-3 + 15e-6)[1]
    ) == [TE_BAND]
    rep, ch = measure(p, te=5e-3 + 8e-6)
    assert "time_tol" in rep["not_checked"] and not failed(ch) and not warned(ch)
    assert failed(measure(P("g30.seq"), te=5e-3, time_tol=1e-6)[1]) == [TE_ITEM]
    rep, ch = measure(P("g30.seq"), te=5e-3, time_tol=6e-6)
    assert (
        not failed(ch)
        and not warned(ch)
        and "time_tol" not in rep["not_checked"]
        and item(ch, "realized TE")["item"] == TE_ITEM.replace("1 us", "6 us")
    )
    # an ADC without gradient: TE at the centre of the ADC window. Echo on sample n//2: half a dwell (10 us) later; the band is one block raster + half a dwell
    tes = [0.012, 0.024, 0.036, 0.048]
    half = "one block raster + half a dwell, ADC without gradient"
    p = cpmg(P("c4.seq"), n_echo=4)
    rep, ch = measure(p, te=tes)
    assert (
        "time_tol" in rep["not_checked"]
        and not failed(ch)
        and not warned(ch)
        and rep["timing_within_raster_band"]
        == [
            f"TE differs from the request by 10.0 us, within {half} (20 us)",
            f"spin-echo time (2 x refocusing centre - previous echo) differs from the k-centre crossing by 10.0 us, within {half} (20 us)",
        ]
    ), rep["timing_within_raster_band"]
    rep, ch = measure(p, te=tes, not_required=["time_tol"])
    te = item(ch, "realized TE")
    assert (
        not failed(ch)
        and te.get("warn")
        and abs(te["detail"]["max_error_us"] - 10.0) < 0.01
        and "time_tol" in rep["waived"]
        and "time_tol" not in rep["not_checked"]
        and te["item"]
        == f"realized TE (excitation centre -> k=0 sample) within 20 us ({half}; time_tol waived)"
        and len(warned(ch)) == 2
    ), (failed(ch), te, warned(ch))
    rep, ch = measure(
        cpmg(P("c4w.seq"), n_echo=4, echo_at_window_centre=True),
        te=tes,
        echo_spacing=0.012,
        time_tol=1e-6,
    )
    assert not failed(ch) and not warned(ch) and rep["echo_spacing_ms"] == [12.0], (
        failed(ch),
        warned(ch),
        rep["echo_spacing_ms"],
    )
    # half a dwell is added to the band for such an ADC only. Dwell 40 us: the echo on sample n//2 is 20 us after the window centre
    p = cpmg(P("c4d.seq"), n_echo=4, dwell=40e-6)
    rep, ch = measure(p, te=tes, not_required=["time_tol"])
    te = item(ch, "realized TE")
    assert (
        not failed(ch)
        and te.get("warn")
        and abs(te["detail"]["max_error_us"] - 20.0) < 0.01
        and "half a dwell" in te["detail"]["note"]
        and "20.0 us" in te["detail"]["note"]
    ), (failed(ch), te)
    # 35 us: beyond 10 + 20 us
    assert (
        f"realized TE (excitation centre -> k=0 sample) within 30 us ({half}; no time_tol given)"
        in failed(measure(p, te=[t + 15e-6 for t in tes])[1])
    )


def test_te_equal_half_tr_follows_time_tol(P):
    """TE = TR/2 is a timing item like TE: time_tol decides when given; without it PASS within 1 us, FAIL beyond one block
    raster of the file, in between no verdict (NOT CHECKED time_tol, INCOMPLETE)."""
    kw = dict(te_half_tr=True, tr=12e-3)
    # TE 6.005 ms at TR 12 ms (k = 0 sample 195 us into the ADC: fill_delay leaves 5 us); the request allows 1 us
    late = gre(P("h_late.seq"), te=6e-3, tr=12e-3, dwell=30e-6)
    rep, ch = measure(late, time_tol=1e-6, **kw)
    assert rep["te_ms"] == [6.005] and rep["tr_ms"] == [12.0], (rep["te_ms"], rep["tr_ms"])
    assert state(ch, HALF) == [(HALF + " within 1 us", "FAIL")] and failed(ch) == [
        HALF + " within 1 us"
    ], ("TE 6.005 ms at TR 12 ms, time_tol 1 us", state(ch, HALF))
    rep, ch = measure(late, time_tol=6e-6, **kw)
    assert (
        state(ch, HALF) == [(HALF + " within 6 us", "PASS")] and not failed(ch) and not warned(ch)
    ), state(ch, HALF)
    # on time: PASS without a tolerance, time_tol not open
    rep, ch = measure(gre(P("h_ok.seq"), te=6e-3, tr=12e-3), **kw)
    assert (
        state(ch, HALF) == [(HALF + " within 1 us", "PASS")]
        and not failed(ch)
        and "time_tol" not in rep["not_checked"]
    ), (state(ch, HALF), failed(ch), rep["not_checked"])
    # 5 us off, no tolerance, every other expectation given: no item; time_tol open; INCOMPLETE and exit 2 under --strict
    full = dict({k: v for k, v in GRE_FULL.items() if k != "te"}, te_half_tr=True)
    text = "TE differs from TR/2 by 5.0 us, within one block raster (10 us)"
    rep, ch = measure(late, **full)
    assert (
        rep["not_checked"] == ["time_tol"]
        and rep["timing_within_raster_band"] == [text]
        and not state(ch, HALF)
        and not failed(ch)
        and not warned(ch)
    ), (
        rep["not_checked"],
        rep.get("timing_within_raster_band"),
        state(ch, HALF),
        failed(ch),
        warned(ch),
    )
    json.dump(full, open(P("half.json"), "w"))
    spec = P("half.json")
    code, out, _ = cli(late, "--spec", spec, "--strict")
    assert (
        code == 2
        and out[-1].startswith("INCOMPLETE: time_tol ")
        and f"NOT CHECKED time_tol: {text}: give --time-tol, the timing tolerance of the request"
        in out
        and not [l for l in out if l.startswith(("VERDICT", "FAIL", "WARN"))]
    ), (code, out[-3:])
    code, out, _ = cli(
        late, "--spec", spec, "--strict", "--not-required", "steady_state", "time_tol"
    )
    w = [l for l in out if l.startswith("WARN ")]
    assert (
        code == 0
        and out[-1].startswith("VERDICT: PASS")
        and out[-1].endswith("; waived: time_tol, steady_state)")
        and len(w) == 1
        and w[0].startswith("WARN " + HALF + WAIVED + ":")
        and "differs by 5.0 us" in w[0]
    ), (code, w, out[-1])
    code, out, _ = cli(late, "--spec", spec, "--strict", "--time-tol", 1e-6)
    bad = [l for l in out if l.startswith("FAIL ")]
    assert (
        code == 1
        and out[-1].startswith("VERDICT: FAIL")
        and len(bad) == 1
        and bad[0].startswith("FAIL " + HALF + " within 1 us:")
    ), (code, bad, out[-1])
    # 20 us off: beyond one block raster, FAIL named with the band
    assert failed(measure(gre(P("h_20.seq"), te=6e-3 + 20e-6, tr=12e-3), **kw)[1]) == [HALF + BAND]
    # the band is one block raster OF THE FILE: 15 us off on a 20 us raster lies inside, 8 us off on a 5 us raster beyond, 3 us inside
    # TE 5245 us, TR/2 5230 us
    rep, ch = measure(
        raster_file(P("h_r20.seq"), 20e-6, 40e-6, tr=10460e-6, gap=5e-3, adc_late=5e-6),
        te_half_tr=True,
        tr=10460e-6,
    )
    assert (
        rep["te_ms"] == [5.245]
        and not failed(ch)
        and not state(ch, HALF)
        and rep["timing_within_raster_band"]
        == ["TE differs from TR/2 by 15.0 us, within one block raster (20 us)"]
    ), (rep["te_ms"], failed(ch), state(ch, HALF), rep.get("timing_within_raster_band"))
    # TE 5218 us, TR/2 5210 us
    rep, ch = measure(
        raster_file(P("h_r5.seq"), 5e-6, 15e-6, tr=10420e-6, gap=5e-3, adc_late=3e-6),
        te_half_tr=True,
        tr=10420e-6,
    )
    assert rep["te_ms"] == [5.218] and failed(ch) == [
        HALF + " within 5 us (one block raster; no time_tol given)"
    ], (rep["te_ms"], failed(ch))
    # TR/2 5215 us
    rep, ch = measure(
        raster_file(P("h_r5b.seq"), 5e-6, 15e-6, tr=10430e-6, gap=5e-3, adc_late=3e-6),
        te_half_tr=True,
        tr=10430e-6,
    )
    assert not failed(ch) and rep["timing_within_raster_band"] == [
        "TE differs from TR/2 by 3.0 us, within one block raster (5 us)"
    ], (failed(ch), rep.get("timing_within_raster_band"))


def test_te_equal_half_tr_takes_tr_per_slice(P):
    """In a multi-slice file TE = TR/2 is judged against the TR per slice (tr_ms), not against the spacing of all excitations."""
    # three interleaved slices 10 ms apart, TR 30 ms per slice, TE 5 ms: half the slice spacing; TR/2 is 15 ms
    rep, ch = measure(
        gre(P("h_ms.seq"), n=8, tr=30e-3, slices=3, te=5e-3), te_half_tr=True, tr=30e-3
    )
    assert state(ch, HALF) == [(HALF + BAND, "FAIL")] and rep["te_minus_half_tr_ms"] == [-10.0], (
        "three slices, TR 30 ms per slice, TE 5 ms",
        rep.get("te_minus_half_tr_ms"),
        state(ch, HALF),
    )
    assert rep["tr_ms"] == [30.0] and rep["slice_spacing_ms"] == [10.0] and rep["te_ms"] == [5.0], (
        rep["tr_ms"],
        rep["slice_spacing_ms"],
        rep["te_ms"],
    )
    assert failed(measure(P("h_ms.seq"), te_half_tr=True, tr=30e-3, time_tol=1e-6)[1]) == [
        HALF + " within 1 us"
    ]
    # one slice: the spacing of the excitations is the TR
    rep, ch = measure(gre(P("h_one.seq"), n=8, tr=10e-3, te=5e-3), te_half_tr=True, tr=10e-3)
    assert (
        rep["te_minus_half_tr_ms"] in ([0.0], [-0.0])
        and not failed(ch)
        and "slice_spacing_ms" not in rep
    ), (rep["te_minus_half_tr_ms"], failed(ch))


def test_echo_spacing(P):
    """Echo spacing = time between consecutive echoes of one excitation (closed form from the builder), line period
    apart; equality and bound."""
    n, fov, dwell = BIPOLAR["n"], BIPOLAR["fov"], BIPOLAR["dwell"]
    p, T = bipolar_gre(P("g_bipolar.seq"))
    # k = 0 is sample n//2 - 1 on the reversed lines and n//2 on the forward ones: the echoes are T + dwell and T - dwell apart in turn
    te = bipolar_echo_times(T)
    rep, ch = measure(p, te=te, matrix=(n, n), fov=fov, line_repeats=ECHOES)
    assert not failed(ch), failed(ch)
    assert rep["echo_spacing_ms"] == [
        round((T - dwell) * 1e3, 4),
        round((T + dwell) * 1e3, 4),
    ] and rep["line_period_ms"] == [round(T * 1e3, 4)], (
        rep["echo_spacing_ms"],
        rep["line_period_ms"],
    )
    assert (
        "echo_spacing" not in rep["not_checked"] and "echo_spacing" in measure(p)[0]["not_checked"]
    )
    kx, tt = seq_text_kx(p, times=True)  # independent: zero crossing of kx from the .seq text
    cross = [
        np.interp(0.0, k if k[0] < k[-1] else k[::-1], t if k[0] < k[-1] else t[::-1])
        for k, t in zip(kx[:ECHOES], tt[:ECHOES])
    ]
    assert np.allclose(np.diff(cross), np.diff(te), atol=5e-8), np.diff(cross)
    es = ES_ITEM + " = requested within 1 us"
    es_band = ES_ITEM + " = requested" + BAND
    assert failed(measure(p, epi=True, echo_spacing=T, time_tol=1e-6)[1]) == [es]
    # one dwell off: beyond one block raster, no dwell term
    assert failed(measure(p, epi=True, echo_spacing=T)[1]) == [es_band]
    # a longer stated spacing is not accepted
    assert failed(measure(p, epi=True, echo_spacing=2 * T)[1]) == [es_band]
    # dwell 10 us: the echoes are one block raster off the line period. A request padded by 1 ns (one way to write an
    # upper bound) is still inside the band (no verdict without time_tol); 0.1 us more, the smallest step of the file format, is outside
    p10, T10 = bipolar_gre(P("g_bipolar_dwell10.seq"), dwell=10e-6)
    rep10, ch10 = measure(p10, epi=True, echo_spacing=T10 + 1e-9)
    assert (
        "time_tol" in rep10["not_checked"]
        and not failed(ch10)
        and not warned(ch10)
        and rep10["timing_within_raster_band"]
        == ["echo spacing differs from the request by 10.0 us, within one block raster (10 us)"]
    ), (rep10["not_checked"], failed(ch10), rep10.get("timing_within_raster_band"))
    assert warned(
        measure(p10, epi=True, echo_spacing=T10 + 1e-9, not_required=["time_tol"])[1]
    ) == [ES_ITEM + " = requested" + WAIVED]
    assert failed(measure(p10, epi=True, echo_spacing=T10 + 1e-7)[1]) == [es_band]
    assert not failed(measure(p, max_echo_spacing=T + dwell + 1e-6)[1])
    assert failed(measure(p, max_echo_spacing=T)[1]) == [ES_ITEM + " <= maximum"]
    assert rep["readout_polarities"] == [-1.0, 1.0], rep["readout_polarities"]
    assert failed(measure(p, monopolar=True, matrix=(n, n), fov=fov)[1]) == ["monopolar readout"]
    print(
        f"echo spacing: bipolar train of {ECHOES} echoes, reversed readout first, {rep['echo_spacing_ms']} ms between consecutive echoes, line period {rep['line_period_ms']} ms; equality and upper bound"
    )


def test_grid_lines(P):
    """With --matrix every (ky, kz) line is counted against the grid."""
    n, nz, sl = 10, 4, 4e-3
    kw = dict(matrix=(n, n, nz), fov=(0.3, 0.3, nz * sl))
    rep, ch = measure(gre(P("g3d.seq"), n=n, nz=nz), line_repeats=1, n_adc=n * nz, **kw)
    assert not failed(ch) and rep["grid_lines"] == {
        "acquired": n * nz,
        "of": n * nz,
        "first_missing_ky_kz": [],
    }, (failed(ch), rep["grid_lines"])
    # kz of partitions is not slice dephasing
    assert (
        "not_judged" in rep["through_slice"]
        and "not_judged" in measure(P("g3d.seq"))[0]["through_slice"]
    )
    rep, ch = measure(gre(P("g3d_nokz.seq"), n=n, nz=nz, encode_kz=False), **kw)
    assert {GRID_ITEM, REACH_ITEM} <= set(failed(ch)) and rep["grid_lines"]["acquired"] == n, (
        failed(ch),
        rep["grid_lines"],
    )
    n = 12
    # 2-D, 12 lines: the even ones include ky = 0
    p = gre(P("g_half.seq"), n=n, every_other_line=True)
    rep, ch = measure(p, matrix=(n, n), fov=0.3)
    assert failed(ch) == [GRID_ITEM] and rep["grid_lines"]["acquired"] == n // 2, failed(ch)
    assert not failed(measure(p, matrix=(n, n), fov=0.3, n_lines=n // 2, line_repeats=1)[1])
    assert failed(measure(p, matrix=(n, n), fov=0.3, n_lines=n // 2 + 1)[1]) == [
        f"number of distinct (ky[, kz]) grid lines acquired = {n // 2 + 1}"
    ]
    rep, ch = measure(gre(P("g_rep.seq"), n=n, repeat_line=7), matrix=(n, n), fov=0.3)
    assert failed(ch) == [GRID_ITEM] and rep["grid_lines"]["first_missing_ky_kz"] == [
        (7 - n // 2, 0)
    ], (failed(ch), rep["grid_lines"])


def test_receive_phase(P):
    """ADC phase must follow the excitation phase whenever excitation phases vary, on every call."""
    name = "ADC phase follows the phase of its own excitation (same difference in every readout)"
    p = gre(P("g_rx.seq"), adc_phase="zero")
    assert failed(measure(p, te=5e-3, tr=12e-3)[1]) == [name]
    assert not failed(measure(p, te=5e-3, tr=12e-3, receive_phase_in_recon=True)[1])
    ch = measure(gre(P("g_ok.seq")), te=5e-3, tr=12e-3)[1]
    assert item(ch, name)["pass"] and not failed(ch)


def test_slice_width_edge(P):
    """A slice width of 1.2 x the stated one, to the step of the profile grid, is inside the 20 % rule."""
    # 1 ms pulse of time-bandwidth product 2: FWHM 6.00 mm on the 0.01 mm grid
    rep, ch = measure(bssfp(P("ssfp.seq")), slice_thickness=5e-3)
    assert not failed(ch) and rep["excitation_slice_fwhm_mm"] == [6.0], (
        failed(ch),
        rep["excitation_slice_fwhm_mm"],
    )
    assert failed(measure(P("ssfp.seq"), slice_thickness=4.9e-3)[1]) == [
        "slice-selective excitation with small-tip FWHM within 20%"
    ]


def test_through_slice(P):
    """kz at the k-centre crossing x slice thickness against the closed form: rephaser area x thickness; |sinc|."""
    sl = 4e-3
    reph = slice_selective_excitation(make_system(), 12, sl)[2]
    cyc = abs(reph) * sl  # cycles left without the rephaser
    rep, ch = measure(gre(P("g_norep.seq"), reph_scale=0.0), slice_thickness=sl)
    ts = rep["through_slice"]
    assert (
        cyc > 1
        and abs(ts["cycles_across_slice"] - cyc) < 2e-3
        and abs(ts["signal_factor"] - abs(np.sinc(cyc))) < 2e-3
    ), (ts, cyc)
    assert [f for f in failed(ch) if f.startswith(SLICE_ITEM)], failed(ch)
    rep, ch = measure(P("g_norep.seq"))  # thickness from the measured profile
    assert [f for f in failed(ch) if f.startswith(SLICE_ITEM)] and rep["through_slice"][
        "thickness_from"
    ].startswith("measured"), failed(ch)
    assert not failed(measure(P("g_norep.seq"), min_slice_signal=0.0)[1])
    p = gre(P("g_rep90.seq"), reph_scale=0.9)  # a tenth of the rephaser missing
    rep, ch = measure(p, slice_thickness=sl)
    ts = rep["through_slice"]
    assert (
        not failed(ch)
        and [w for w in warned(ch) if w.startswith(SLICE_ITEM)]
        and abs(ts["signal_factor"] - abs(np.sinc(0.1 * cyc))) < 2e-3
    ), (failed(ch), warned(ch), ts)
    assert [
        f
        for f in failed(measure(p, slice_thickness=sl, min_slice_signal=0.99)[1])
        if f.startswith(SLICE_ITEM)
    ]
    assert not failed(measure(p, slice_thickness=sl, min_slice_signal=0.9)[1])
    rep, ch = measure(gre(P("g_ok.seq")), slice_thickness=sl)
    assert (
        rep["through_slice"]["signal_factor"] > 0.999
        and item(ch, SLICE_ITEM)["pass"]
        and not warned(ch)
    ), rep["through_slice"]
    # spin echo: crusher after the refocusing pulse 60 % short leaves 1.2 of its 2 cycles; 10 % short leaves 0.2
    rep, ch = measure(spin_echo(P("se_cr40.seq"), n=4, crush_post_scale=0.4), slice_thickness=5e-3)
    assert abs(rep["through_slice"]["cycles_across_slice"] - 1.2) < 2e-3 and [
        f for f in failed(ch) if f.startswith(SLICE_ITEM)
    ], (rep["through_slice"], failed(ch))
    rep, ch = measure(spin_echo(P("se_cr90.seq"), n=4, crush_post_scale=0.9), slice_thickness=5e-3)
    assert (
        abs(rep["through_slice"]["signal_factor"] - abs(np.sinc(0.2))) < 2e-3
        and not failed(ch)
        and [w for w in warned(ch) if w.startswith(SLICE_ITEM)]
    ), rep["through_slice"]
    print(
        f"through-slice: no rephaser leaves {cyc:.3f} cycles (FAIL), 90 % of it {0.1 * cyc:.3f} cycle (WARN, factor {abs(np.sinc(0.1 * cyc)):.4f}); unequal crushers likewise"
    )


def test_spin_echo_rules(P):
    """Spin-echo time against the k-centre crossing, refocusing flip angle, and crushers next to diffusion-like lobes."""
    key = "spin_echo_minus_k_centre_crossing_us"
    p = spin_echo(P("se_late.seq"), n=4, refoc_late=100e-6)
    rep, ch = measure(p, te=30e-3)
    # pulse 100 us late: spin echo 200 us after the crossing
    assert (
        failed(ch) == [SE_ITEM[: -len(" within 1 us")] + BAND] and abs(rep[key][0] - 200.0) < 0.5
    ), (failed(ch), rep[key])
    assert not failed(measure(p, te=30e-3, asymmetric_echo=True)[1])
    rep, ch = measure(spin_echo(P("se4.seq"), n=4), te=30e-3, time_tol=1e-6)
    assert item(ch, SE_ITEM)["pass"] and not failed(ch) and not warned(ch), rep[key]
    p = spin_echo(P("se150.seq"), n=4, refocus_flip=150.0)
    rep, ch = measure(p, refocus_flip=180)
    assert (
        failed(ch) == ["refocusing flip angle"] and abs(rep["refocusing_flip_deg"][0] - 150) < 0.25
    ), rep["refocusing_flip_deg"]
    assert (
        not failed(measure(p, refocus_flip=150)[1])
        and "refocus_flip" in measure(p)[0]["not_checked"]
    )
    # equal z lobes of 20 cycles per slice outside the crushers (as a diffusion pair): the crusher is the lobe next to the pulse
    rep, ch = measure(
        spin_echo(P("se_dw.seq"), n=4, z_lobe_cycles=20.0),
        te=30e-3,
        crusher_range=(600, 1200),
        slice_thickness=5e-3,
    )
    cm = rep["crusher_moment_cycles_m"]
    ref = measure(P("se4.seq"), crusher_range=(600, 1200))[0]["crusher_moment_cycles_m"]
    assert (
        not failed(ch)
        and cm["before_refocusing"][0] > 4000
        and abs(cm["nearest_lobes"]["before_refocusing"][0] - ref["before_refocusing"][0]) < 0.5
    ), (failed(ch), cm, ref)
    print(
        "spin echo: refocusing pulse 100 us late FAILS (echo 200 us off the k-centre crossing); flip against --refocus-flip; crushers next to other z lobes",
        cm["nearest_lobes"],
    )


def test_roles_and_slices(P):
    """Pulses tagged saturation are not excitations; TR is per slice when excitations differ in frequency offset."""
    rep, ch = measure(
        gre(P("g_fs.seq"), n=8, tr=30e-3, fatsat=True),
        te=5e-3,
        tr=30e-3,
        flip=12,
        min_spoil_cycles=2,
        slice_thickness=4e-3,
    )
    assert (
        not failed(ch)
        and rep["rf_other_pulses"] == {"saturation": 12}
        and rep["rf_roles"] == {"excitation": 12, "inversion": 0, "refocusing": 0}
    ), (failed(ch), rep["rf_roles"])
    kw = dict(
        te=5e-3, tr=30e-3, flip=12, matrix=(8, 8), fov=0.3, line_repeats=3, slice_thickness=4e-3
    )
    # the fixture counts the RF spoiling phase per slice
    rep, ch = measure(gre(P("g_ms.seq"), n=8, tr=30e-3, slices=3), rf_spoil=117, **kw)
    assert (
        not failed(ch)
        and rep["tr_ms"] == [30.0]
        and rep["slice_spacing_ms"] == [10.0]
        and rep["slices"] == 3
    ), (failed(ch), rep["tr_ms"], rep.get("slice_spacing_ms"))
    assert failed(measure(P("g_ms.seq"), rf_spoil=50, **kw)[1]) == [
        "quadratic RF spoiling increment"
    ]


def test_spoiler_and_moments(P):
    """Spoiler on any axis; a spoiler expectation that cannot be measured FAILS; un-rewound phase encoding is a WARN."""
    ch = measure(
        gre(P("g_xsp.seq"), spoil_axis="x"),
        min_spoil_cycles=2,
        slice_thickness=4e-3,
        matrix=(12, 12),
        fov=0.3,
    )[1]
    # 3 cycles per 25 mm voxel on x
    assert not failed(ch) and item(ch, "post-readout spoiler on any axis")["pass"], failed(ch)
    p = gre(P("g_nosp.seq"), spoiler=False)
    # nothing to measure it with
    assert failed(measure(p, min_spoil_cycles=2)[1]) == [
        "post-readout z spoiler (cycles per slice)"
    ]
    assert failed(
        measure(p, min_spoil_cycles=2, slice_thickness=4e-3, matrix=(12, 12), fov=0.3)[1]
    ) == ["post-readout z spoiler (cycles per slice)"]
    w = "net gradient moment per TR differs between TRs of an RF-spoiled file"
    rep, ch = measure(gre(P("g_norew.seq"), pe_rewind=False), matrix=(12, 12), fov=0.3)
    # ky from -6 to 4 in the TRs that are closed by a next excitation
    assert (
        not failed(ch)
        and [x for x in warned(ch) if x.startswith(w)]
        and abs(item(ch, w)["detail"]["spread_xy_cycles_across_fov"][1] - 10.0) < 0.01
    ), warned(ch)
    assert not warned(measure(gre(P("g_ok.seq")), matrix=(12, 12), fov=0.3)[1])


def test_radial(P):
    """Step, reach and centre of a file that is not parallel lines; gap of spokes = largest angle between neighbouring
    spoke directions x reach, against the closed form; NOT CHECKED where there is no measure."""
    n, spokes = 32, 31
    rep, ch = measure(radial(P("rad.seq"), n=n, spokes=spokes), **RADIAL_FULL)
    assert (
        not failed(ch)
        and not warned(ch)
        and rep["not_checked"] == []
        and rep["trajectory"] == "not parallel lines"
    ), (failed(ch), warned(ch), rep["not_checked"])
    # 31 spokes through the centre at i x 360/31 deg: 62 directions 180/31 deg apart; reach n/2 (first sample at -(n/2)/FOV)
    gap = np.pi / spokes * n / 2
    got, gm = rep[GAP], rep["gap_measure"]
    assert (
        abs(got - gap) < 2e-3
        and abs(spoke_gap([i * 2 * np.pi / spokes for i in range(spokes)], n) - gap) < 1e-9
    ), (got, gap)
    assert (
        gm["spoke_directions"] == 2 * spokes
        and abs(gm["angle_deg"] - 180 / spokes) < 1e-3
        and abs(gm["reach_units_of_1_over_fov"] - n / 2) < 1e-3
    ), gm
    assert (
        rep["readout_paths"] == {"readouts": spokes, "distinct": spokes, "min": 1, "max": 1}
        and item(ch, SPOKE_ITEM.format("1.7"))["pass"]
    ), rep["readout_paths"]
    assert failed(measure(P("rad.seq"), **dict(RADIAL_FULL, max_gap=1.5))[1]) == [
        SPOKE_ITEM.format("1.5")
    ]
    # planted: 3 neighbouring spokes left out (the orientation of spoke i is (2 i mod 31) x 180/31 deg): 4 x the angle
    keep = [i * 2 * np.pi / spokes for i in range(spokes) if (2 * i) % spokes not in (10, 11, 12)]
    rep, ch = measure(
        radial(P("rad_block.seq"), n=n, angles=keep), **dict(RADIAL_FULL, n_adc=len(keep))
    )
    got_b = rep[GAP]
    assert (
        abs(got_b - 4 * gap) < 2e-3
        and abs(spoke_gap(keep, n) - 4 * gap) < 1e-9
        and failed(ch) == [SPOKE_ITEM.format("1.7")]
    ), (got_b, 4 * gap, failed(ch))
    assert failed(
        measure(radial(P("rad_105.seq"), n=n, spokes=spokes, grad_scale=1.05), **RADIAL_FULL)[1]
    ) == ["sample step along every readout <= 1/FOV (relative tolerance 1/N)"]
    assert REACH_ITEM in failed(
        measure(radial(P("rad_one.seq"), n=n, spokes=spokes, one_angle=True), **RADIAL_FULL)[1]
    )
    ga = [(i * np.deg2rad(111.246117975)) % np.pi for i in range(30)]
    rep, ch = measure(
        radial(P("rad_ga.seq"), n=n, spokes=30, golden=True),
        te=4e-3,
        tr=10e-3,
        flip=20,
        slice_thickness=5e-3,
        rf_spoil=117,
        matrix=(n, n),
        fov=0.2,
    )
    got_ga = rep[GAP]
    assert (
        not failed(ch) and "max_gap" in rep["not_checked"] and abs(got_ga - spoke_gap(ga, n)) < 2e-3
    ), (failed(ch), rep["not_checked"], got_ga, spoke_gap(ga, n))
    # no measure: the same file read as a 3-D acquisition (two partitions). --max-gap is then neither judged nor open
    rep, ch = measure(
        P("rad.seq"),
        **dict(
            {k: v for k, v in RADIAL_FULL.items() if k != "min_slice_signal"},
            matrix=(n, n, 2),
            fov=(0.2, 0.2, 0.01),
            max_gap=0.1,
        ),
    )
    assert (
        not failed(ch)
        and rep["not_checked"] == []
        and rep["max_gap_not_measured"].startswith("3-D")
        and GAP not in rep
    ), (failed(ch), rep["not_checked"], rep.get("max_gap_not_measured"))
    assert (
        "max_gap"
        not in measure(P("rad.seq"), matrix=(n, n, 2), fov=(0.2, 0.2, 0.01))[0]["not_checked"]
    )
    print(
        f"radial: {spokes} spokes, gap {got:.3f}/FOV (closed form pi/{spokes} x {n // 2} = {gap:.3f}); 3 neighbouring spokes missing {got_b:.3f} (4 x = {4 * gap:.3f}); gradient x 1.05 FAILS "
        f"the step, one angle FAILS the reach; golden-angle 30 spokes {got_ga}/FOV (from the angles {spoke_gap(ga, n):.3f}) printed, no verdict without --max-gap; read as 3-D: NOT CHECKED"
    )


def test_spiral(P):
    """Gap of a spiral = largest radial spacing between neighbouring turns, against the closed form of an Archimedean
    spiral built here; two neighbouring arms left out triple it; a file without two crossings per ray is NOT CHECKED, not a FAIL."""
    n, arms, turns = 56, 8, 4
    rep, ch = measure(spiral(P("sp.seq"), n=n, arms=arms, turns=turns), **SPIRAL_FULL)
    spacing = n / 2 / (turns * arms)  # 28 / 32 = 0.875
    got, step = rep[GAP], rep["readout_step_max_units_of_1_over_fov"]
    assert (
        not failed(ch)
        and not warned(ch)
        and rep["not_checked"] == []
        and item(ch, TURN_ITEM.format("1"))["pass"]
    ), (failed(ch), warned(ch), rep["not_checked"])
    assert (
        step < 0.3
        and abs(got - spacing) <= step
        and rep["gap_measure"]["crossings_per_ray_min_max"][0] >= turns * arms - 2
    ), (got, spacing, step, rep["gap_measure"])
    # planted: arms 3 and 4 left out
    rep, ch = measure(
        spiral(P("sp_6.seq"), n=n, arms=arms, turns=turns, skip=(3, 4)),
        **dict(SPIRAL_FULL, n_adc=arms - 2),
    )
    got6 = rep[GAP]
    assert abs(got6 - 3 * spacing) <= step and failed(ch) == [TURN_ITEM.format("1")], (
        got6,
        3 * spacing,
        failed(ch),
    )
    assert not failed(measure(P("sp_6.seq"), **dict(SPIRAL_FULL, n_adc=arms - 2, max_gap=3.0))[1])
    # four arms of a quarter turn: every ray is crossed once, so there is no spacing between turns to measure
    p = spiral(P("sp_short.seq"), n=n, arms=4, turns=0.25)
    kw = dict(SPIRAL_FULL, n_adc=4)
    rep, ch = measure(p, **kw)
    assert (
        not failed(ch)
        and rep["not_checked"] == []
        and "rays" in rep["max_gap_not_measured"]
        and GAP not in rep
    ), (failed(ch), rep["not_checked"], rep.get("max_gap_not_measured"))
    assert (
        "max_gap"
        not in measure(p, **{k: v for k, v in kw.items() if k != "max_gap"})[0]["not_checked"]
    )
    json.dump(kw, open(P("sp_short.json"), "w"))
    code, out, _ = cli(p, "--spec", P("sp_short.json"), "--strict")
    assert (
        code == 0
        and out[-1].startswith("VERDICT: PASS")
        and [l for l in out if l.startswith("NOT CHECKED max_gap: ")]
        and not [l for l in out if l.startswith("FAIL")]
    ), (code, out[-3:])
    print(
        f"spiral: {arms} arms x {turns} turns over {n}/FOV, radial spacing between turns {got:.3f}/FOV (closed form {spacing:.3f}, sample step {step:.3f}); arms 3 and 4 left out {got6:.3f} (closed form {3 * spacing:.3f}); "
        "four arms of a quarter turn: NOT CHECKED max_gap, exit 0 under --strict"
    )


def test_steady_state(P):
    """First acquired excitation against the steady state: the checker's recursion against a Bloch loop with spoiling."""
    flip, tr, t1 = 12.0, 12e-3, 0.8

    def bloch(n_before):
        """Signal of excitation number n_before relative to the steady state, minus 1: rotation about x, then
        transverse magnetization set to 0, then T1 recovery."""
        m = np.array([0.0, 0.0, 1.0])
        a = np.deg2rad(flip)
        R = np.array([[1, 0, 0], [0, np.cos(a), np.sin(a)], [0, -np.sin(a), np.cos(a)]])
        sig = []
        for _ in range(3000):
            m = R @ m
            sig.append(np.hypot(m[0], m[1]))
            m = np.array([0.0, 0.0, 1 + (m[2] - 1) * np.exp(-tr / t1)])
        return sig[n_before] / sig[-1] - 1

    p0, p200 = gre(P("g_d0.seq"), dummies=0), gre(P("g_d200.seq"), dummies=200)
    rep, ch = measure(p0, t1=t1, steady_state_tol=0.05)
    got = rep["steady_state"]["first_acquired_minus_steady_state_fraction"][0]
    assert (
        abs(got - bloch(0)) < 1e-4
        and got > 0.5
        and failed(ch)
        == [
            "spoiled steady state: every acquired excitation within 0.05 of the steady-state signal"
        ]
    ), (got, bloch(0), failed(ch))
    rep, ch = measure(p200, t1=t1, steady_state_tol=0.05)
    got200 = rep["steady_state"]["first_acquired_minus_steady_state_fraction"][0]
    assert abs(got200 - bloch(200)) < 1e-4 and not failed(ch), (got200, bloch(200), failed(ch))
    assert (
        "steady_state" in measure(p0)[0]["not_checked"]
        and "steady_state" not in measure(spin_echo(P("se4.seq"), n=4))[0]["not_checked"]
    )
    # not covered: no verdict possible
    assert failed(measure(P("se4.seq"), t1=t1, steady_state_tol=0.05)[1]) == [
        "spoiled steady state"
    ]
    print(
        f"steady state (flip {flip:g} deg, TR {tr * 1e3:g} ms, T1 {t1} s): first acquired excitation {got * 100:+.1f} % without preparation, {got200 * 100:+.2f} % after 200"
    )


def test_profile_once_per_pulse(P):
    """The slice profile is computed once per distinct pulse, with the same value."""
    p = gre(P("g_ok.seq"))
    calls = []
    orig = ces.small_tip_fwhm

    def counting(r, wz, extent):
        calls.append(1)
        return orig(r, wz, extent)

    ces.small_tip_fwhm = counting
    try:
        rep = measure(p, slice_thickness=4e-3)[0]
    finally:
        ces.small_tip_fwhm = orig
    s = pp.Sequence()
    s.read(p)
    wz = list(s.waveforms())[2]
    direct = orig(
        {"rf": s.get_block(1).rf, "block_start": 0.0},
        (np.asarray(wz[0]), np.asarray(wz[1])),
        2 * 4e-3,
    )
    assert (
        len(calls) == 1
        and rep["rf_roles"]["excitation"] == 16
        and rep["excitation_slice_fwhm_mm"] == [round(direct * 1e3, 3)]
    ), (len(calls), rep["excitation_slice_fwhm_mm"], direct)
    print(
        f"slice profile: 1 computation for 16 identical excitations, FWHM {rep['excitation_slice_fwhm_mm']} mm as computed directly"
    )


def test_not_checked_names_what_applies(P):
    """NOT CHECKED lists what the file contains and lacks an expectation; an expectation without a measurement FAILS."""
    p = gre(P("g_ok.seq"))
    rep, ch = measure(p, **GRE_FULL)
    assert (
        rep["not_checked"] == []
        and rep["waived"] == ["steady_state"]
        and not failed(ch)
        and not warned(ch)
    ), (rep["not_checked"], failed(ch), warned(ch))
    bare = measure(p)[0]["not_checked"]
    assert (
        "ti" not in bare
        and "crusher_range" not in bare
        and {"te", "tr", "flip", "rf_spoil", "matrix", "min_slice_signal", "steady_state"}
        <= set(bare)
    ), bare
    assert failed(measure(p, ti=[])[1]) == [
        "realized TI (inversion centre -> excitation centre) within 1 us"
    ]
    assert failed(measure(p, ti=[0.1])[1]) == [
        "realized TI (inversion centre -> excitation centre) within 1 us"
    ]
    se = spin_echo(P("se4.seq"), n=4)
    rep, ch = measure(se, **SE_FULL)
    assert rep["not_checked"] == [] and not failed(ch) and not warned(ch), (
        rep["not_checked"],
        failed(ch),
        warned(ch),
    )
    rep, ch = measure(se, **{k: v for k, v in SE_FULL.items() if k != "crusher_range"})
    assert rep["not_checked"] == ["crusher_range"]
    assert "ti" in measure(ir_gre(P("ir2.seq"), n=2), te=5e-3)[0]["not_checked"]
    # needs fov; needs matrix; needs the PNS model; TE is not TR/2; needs t1
    for kw in (
        dict(matrix=(12, 12)),
        dict(line_repeats=1),
        dict(pns_max=0.8),
        dict(te_half_tr=True, tr=12e-3),
        dict(steady_state_tol=0.1),
    ):
        assert len(failed(measure(p, **kw)[1])) == 1, kw
    # two excitations only
    assert failed(measure(half_pulse(P("hp.seq")), rf_spoil=117)[1]) == [
        "quadratic RF spoiling increment"
    ]
    try:
        measure(p, not_required=["no_such_name"])
        raise RuntimeError("unknown name accepted")
    except ValueError:
        pass


def test_command_line_verdict_and_spec(P):
    """Last line and exit status; --spec gives the report of the equal flags; --spec-template lists every key."""
    p = gre(P("g_ok.seq"))
    code, out, _ = cli(p, "--te", 0.005, "--tr", 0.012)
    assert (
        code == 0
        and out[-1].startswith("INCOMPLETE: ")
        and "--not-required" in out[-1]
        and any(l.startswith("NOT CHECKED flip: ") for l in out)
    ), (code, out[-1])
    code2, out2, _ = cli(p, "--te", 0.005, "--tr", 0.012, "--strict", new_process=True)
    assert code2 == 2 and out2 == out, (code2, out2[-1])
    spec = {k: v for k, v in GRE_FULL.items() if k != "not_required"}
    spec["not_required"] = ["steady_state"]  # a list as the last key
    json.dump(spec, open(P("spec.json"), "w"))
    flags = [
        "--te",
        0.005,
        "--tr",
        0.012,
        "--flip",
        12,
        "--slice-thickness",
        0.004,
        "--min-slice-signal",
        0.99,
        "--rf-spoil",
        117,
        "--min-spoil-cycles",
        2,
        "--matrix",
        12,
        12,
        "--fov",
        0.3,
        "--monopolar",
        "--line-repeats",
        1,
        "--n-adc",
        12,
        "--max-grad",
        32,
        "--max-slew",
        130,
        "--not-required",
        "steady_state",
        "--rf-dead-time",
        100e-6,
        "--rf-ringdown-time",
        20e-6,
        "--adc-dead-time",
        10e-6,
        "--strict",
    ]
    c1, o1, e1 = cli(p, "--spec", P("spec.json"), "--strict", new_process=True)
    c2, o2, _ = cli(p, *flags)
    assert (
        c1 == c2 == 0
        and o1 == o2
        and o1[-1].startswith("VERDICT: PASS")
        and not [l for l in o1 if l.startswith(("FAIL", "WARN"))]
    ), (c1, c2, e1, o1[-1])
    assert any(l.startswith("NOT CHECKED steady_state (waived") for l in o1) and all(
        l.split(":")[0].split(" ")[0] in ('{"rf_roles"', "PASS", "NOT", "VERIFY", "VERDICT")
        for l in o1
    ), o1
    # the command line overrides the file
    c3, o3, _ = cli(p, "--spec", P("spec.json"), "--te", 0.0055, "--strict")
    assert (
        c3 == 1
        and o3[-1].startswith("VERDICT: FAIL")
        and any(l.startswith("FAIL realized TE") for l in o3)
    ), (c3, o3[-1])
    # a FAIL and open names: both in the last line, exit 1
    c3, o3, _ = cli(p, "--te", 0.0055, "--strict")
    assert (
        c3 == 1
        and o3[-1].startswith("INCOMPLETE: ")
        and o3[-1].endswith("1 item(s) FAIL")
        and o3[-2].startswith("VERDICT: FAIL")
    ), (c3, o3[-2:])
    json.dump(dict(spec, flipp=12), open(P("bad.json"), "w"))  # a misspelled key
    c4, _, e4 = cli(p, "--spec", P("bad.json"))
    assert c4 == 2 and "unknown key" in e4 and "flipp" in e4, (c4, e4)
    c5, _, e5 = cli(p, "--not-required", "no_such_name")
    assert c5 == 2 and "unknown name" in e5, (c5, e5)
    c6, o6, _ = cli(p, "--ti")
    assert c6 == 1 and any(l.startswith("FAIL realized TI") for l in o6), (c6, o6)
    c7, o7, _ = cli("--spec-template")
    tpl = json.loads("\n".join(o7))
    keys = [k for k in tpl if not k.startswith("_")]
    assert (
        c7 == 0
        and all(tpl[k] is None and tpl["_" + k] for k in keys)
        and set(GRE_FULL) <= set(keys)
        and "spec" not in keys
    ), keys
    json.dump(tpl, open(P("tpl.json"), "w"))
    c8, o8, _ = cli(p, "--spec", P("tpl.json"))
    c9, o9, _ = cli(p)
    assert c8 == c9 == 0 and o8 == o9 and o9[-1].startswith("INCOMPLETE: ")
    print(
        f"command line: INCOMPLETE last and exit 2 under --strict; --spec equals the flags ({len(o1)} lines); unknown key and unknown name exit 2; template has {len(keys)} keys"
    )


def test_file_on_its_own_raster_times_passes(P):
    """A file that is valid on its own 5 us block and gradient raster passes the Pulseq timing check; the timing band and
    the continuity tolerance are one raster of the file; raster times that a file does not state are named in a WARN."""
    p = raster_file(P("r5.seq"), 5e-6, 15e-6)
    rep, ch = measure(p, tr=4e-3)
    assert item(ch, "pulseq timing")["pass"] and not failed(ch), (
        "valid file on a 5 us raster",
        item(ch, "pulseq timing")["pass"],
        str(item(ch, "pulseq timing")["detail"])[:160],
    )
    assert (
        rep["raster_times_us"] == {"block": 5.0, "gradient": 5.0, "rf": 1.0, "adc": 0.1}
        and "raster_times_assumed" not in rep
        and not warned(ch)
    ), (rep["raster_times_us"], warned(ch))
    out = cli(p, "--tr", 4e-3)[1]
    assert json.loads(out[0])["raster_times_us"] == rep["raster_times_us"] and any(
        l.startswith("PASS pulseq timing") for l in out
    ), out[:2]
    # the band of a timing without time_tol is one block raster OF THE FILE: 4 us off lies inside 5 us, 8 us off beyond; 15 us off lies inside 20 us
    rep, ch = measure(p, tr=4e-3 + 4e-6)
    assert rep["timing_within_raster_band"] == [
        "TR differs from the request by 4.0 us, within one block raster (5 us)"
    ] and not failed(ch), (rep.get("timing_within_raster_band"), failed(ch))
    assert failed(measure(p, tr=4e-3 + 8e-6)[1]) == [
        TR_WHAT + " within 5 us (one block raster; no time_tol given)"
    ]
    rep, ch = measure(raster_file(P("r20.seq"), 20e-6, 40e-6), tr=4e-3 + 15e-6)
    assert (
        item(ch, "pulseq timing")["pass"]
        and not failed(ch)
        and rep["timing_within_raster_band"]
        == ["TR differs from the request by 15.0 us, within one block raster (20 us)"]
    )

    # continuity: 5 % of one raster step at the maximum slew = 0.05 x 250 T/m/s x gamma x raster: 2661 Hz/m at 5 us, 5322 Hz/m at 10 us
    def tol(raster):
        return 0.05 * 250 * G * raster

    first = 0.75 * tol(10e-6)
    assert tol(5e-6) < first < tol(10e-6)
    j5 = measure(raster_file(P("r5_jump.seq"), 5e-6, first=first), max_slew=250)[0][
        "gradient_jumps_per_axis"
    ]
    j10 = measure(raster_file(P("r10_jump.seq"), 10e-6, first=first), max_slew=250)[0][
        "gradient_jumps_per_axis"
    ]
    assert j5 == [3, 0, 0] and j10 == [0, 0, 0], (j5, j10)
    # the same file without its four raster definitions: pypulseq's defaults (the values it was written with), named in a WARN; every other item unchanged
    p10 = raster_file(P("r10.seq"), 10e-6, 30e-6)
    ref, ch_ref = measure(p10, tr=4e-3)
    open(P("r10_nodef.seq"), "w").write(
        "".join(l for l in open(p10) if not l.split(" ")[0].endswith(("Raster", "RasterTime")))
    )
    rep, ch = measure(P("r10_nodef.seq"), tr=4e-3)
    w = [c for c in ch if c.get("warn")]
    assert "raster_times_assumed" not in ref and rep["raster_times_assumed"] == [
        "BlockDurationRaster",
        "GradientRasterTime",
        "RadiofrequencyRasterTime",
        "AdcRasterTime",
    ], rep.get("raster_times_assumed")
    assert (
        rep["raster_times_us"]
        == ref["raster_times_us"]
        == {"block": 10.0, "gradient": 10.0, "rf": 1.0, "adc": 0.1}
        and len(w) == 1
        and w[0]["item"].startswith("raster times that the [DEFINITIONS]")
        and w[0]["detail"]["assumed"] == rep["raster_times_assumed"]
        and [c for c in ch if not c.get("warn")] == ch_ref
    ), (rep["raster_times_us"], w)
    print(
        "raster times of the file: a file on 5 us block and gradient rasters passes the Pulseq timing check; the band without time_tol is 5 us there and 20 us on a 20 us raster; "
        f"a first value of {first:.0f} Hz/m is a jump on a 5 us raster (tolerance {tol(5e-6):.0f} Hz/m) and none on 10 us ({tol(10e-6):.0f}); a file without raster definitions gets a WARN that names the four"
    )


def test_event_off_the_gradient_raster_of_the_file_fails(P):
    """30 us ramps in a file whose gradient raster is 20 us: the Pulseq timing check FAILS and names the ramp."""
    p = raster_file(P("r20_bad.seq"), 20e-6, 30e-6)
    rep, ch = measure(p, tr=4e-3)
    t = item(ch, "pulseq timing")
    assert not t["pass"] and failed(ch) == ["pulseq timing"], (
        "30 us ramps on a 20 us gradient raster",
        "PASS" if t["pass"] else "FAIL",
        failed(ch),
    )
    assert (
        "rise_time" in t["detail"][0]
        and "grad_raster_time" in t["detail"][0]
        and rep["raster_times_us"]["gradient"] == 20.0
    ), (t["detail"], rep["raster_times_us"])
    code, out, _ = cli(p, "--tr", 4e-3)
    assert code == 1 and any(l.startswith("FAIL pulseq timing") for l in out), (code, out[1])
    # the same ramps are valid on a 10 us gradient raster
    assert item(measure(raster_file(P("r10.seq"), 10e-6, 30e-6))[1], "pulseq timing")["pass"]


def test_verdict_names_what_was_waived(P):
    """The PASS verdict names the expectations waived with --not-required, 'none' when none."""

    def last(out):
        return out[-1] if out else "(no output)"

    json.dump(GRE_FULL, open(P("spec.json"), "w"))
    code, out, _ = cli(gre(P("g_ok.seq")), "--spec", P("spec.json"), "--strict")
    assert (
        code == 0
        and last(out).startswith("VERDICT: PASS (")
        and last(out).endswith("; waived: steady_state)")
    ), ("steady_state waived", code, last(out))
    # the command line replaces the list of the file
    json.dump(
        {k: v for k, v in GRE_FULL.items() if k != "min_slice_signal"}, open(P("two.json"), "w")
    )
    code, out, _ = cli(
        P("g_ok.seq"),
        "--spec",
        P("two.json"),
        "--strict",
        "--not-required",
        "steady_state",
        "min_slice_signal",
    )
    assert (
        code == 0
        and last(out).startswith("VERDICT: PASS (")
        and last(out).endswith("; waived: min_slice_signal, steady_state)")
    ), (code, last(out))
    # steady state judged: nothing to waive
    json.dump(
        dict(
            {k: v for k, v in GRE_FULL.items() if k != "not_required"},
            t1=[0.8],
            steady_state_tol=0.03,
        ),
        open(P("judged.json"), "w"),
    )
    code, out, _ = cli(gre(P("g_d200.seq"), dummies=200), "--spec", P("judged.json"), "--strict")
    assert (
        code == 0
        and last(out).startswith("VERDICT: PASS (")
        and last(out).endswith("; waived: none)")
    ), (code, last(out))
    # 4 preparation excitations: the steady-state item FAILS; no PASS line
    code, out, _ = cli(P("g_ok.seq"), "--spec", P("judged.json"), "--strict")
    assert (
        code == 1
        and not [l for l in out if l.startswith("VERDICT: PASS")]
        and last(out).startswith("VERDICT: FAIL")
    ), (code, last(out))


def correct_files(P):
    """(name, path, every expectation that applies, expected WARN items) of the correct fixtures; 'margin' stands for the
    WARN of a value within 2 % of a limit."""
    limits = dict(max_grad=32, max_slew=130, **DEAD)
    p_epi, info = epi(P("epi.seq"))
    p_os, info_os = epi(
        P("epi_os.seq"), n=20, fov=0.205, dwell=2e-6, te=0.027, oversample=2, extra=1
    )
    g8 = dict(GRE_FULL, tr=30e-3, matrix=(8, 8))
    p_bipolar, T = bipolar_gre(P("g_bipolar.seq"))
    cartesian = dict(
        te=6e-3,
        tr=20e-3,
        flip=15,
        slice_thickness=5e-3,
        min_slice_signal=0.99,
        rf_spoil=117,
        min_spoil_cycles=2,
        matrix=(32, 32),
        fov=0.2,
        monopolar=True,
        line_repeats=1,
        n_adc=32,
        not_required=["steady_state"],
    )
    echo_train = dict(
        te=[0.012 * i for i in range(1, 9)],
        flip=90,
        refocus_flip=180,
        cpmg=True,
        crusher_range=(600, 1500),
        n_adc=8,
    )
    line = dict(
        te=5.0037e-3,
        flip=12,
        slice_thickness=5e-3,
        min_slice_signal=0.99,
        matrix=(14, 14),
        fov=0.23,
        line_repeats=1,
        n_adc=14,
        not_required=["tr", "min_spoil_cycles", "steady_state"],
    )
    cases = [
        ("cartesian_gre", cartesian_gre(P("f_gre.seq")), cartesian, []),
        (
            "cartesian_gre, 12 lines after 3 preparation excitations",
            cartesian_gre(P("g.seq"), n=12, dummies=3),
            dict(cartesian, matrix=(12, 12), n_adc=12),
            [],
        ),
        ("gre 2-D", gre(P("g_ok.seq")), GRE_FULL, []),
        ("gre, spoiler on the read axis", gre(P("g_xsp.seq"), spoil_axis="x"), GRE_FULL, []),
        (
            "gre, fat saturation pulse",
            gre(P("g_fs.seq"), n=8, tr=30e-3, fatsat=True),
            dict(g8, n_adc=8),
            [],
        ),
        (
            "gre, three interleaved slices",
            gre(P("g_ms.seq"), n=8, tr=30e-3, slices=3),
            dict(g8, line_repeats=3, n_adc=24),
            [],
        ),
        (
            f"gre, {ECHOES} bipolar echoes, reversed readout first",
            p_bipolar,
            dict(
                {k: v for k, v in GRE_FULL.items() if k != "monopolar"},
                te=bipolar_echo_times(T),
                tr=BIPOLAR["tr"],
                matrix=(BIPOLAR["n"], BIPOLAR["n"]),
                fov=BIPOLAR["fov"],
                line_repeats=ECHOES,
                n_adc=BIPOLAR["n"] * ECHOES,
            ),
            [],
        ),
        (
            "gre 3-D",
            gre(P("g3d.seq"), n=10, nz=4),
            dict(
                te=5e-3,
                tr=12e-3,
                flip=12,
                slice_thickness=4e-3,
                rf_spoil=117,
                min_spoil_cycles=2,
                matrix=(10, 10, 4),
                fov=(0.3, 0.3, 0.016),
                line_repeats=1,
                n_adc=40,
                not_required=["steady_state"],
            ),
            [],
        ),
        (
            "gre, 200 preparation excitations",
            gre(P("g_d200.seq"), dummies=200),
            dict(
                {k: v for k, v in GRE_FULL.items() if k != "not_required"},
                t1=[0.8],
                steady_state_tol=0.03,
            ),
            [],
        ),
        # gaps from the closed forms: 31 spokes pi/31 x 16 = 1.621/FOV; 30 golden-angle spokes 10.03 deg x 16 = 2.801/FOV; spiral 28 / (4 x 8) = 0.875/FOV
        ("radial, 31 spokes", radial(P("rad.seq")), RADIAL_FULL, []),
        (
            "radial, 30 golden-angle spokes",
            radial(P("rad_ga.seq"), spokes=30, golden=True),
            dict(RADIAL_FULL, n_adc=30, max_gap=3.0),
            [],
        ),
        ("spiral, 8 arms of 4 turns", spiral(P("sp.seq")), SPIRAL_FULL, []),
        (
            "spiral, 4 arms of a quarter turn (no spacing between turns to measure: max_gap is not required)",
            spiral(P("sp_short.seq"), arms=4, turns=0.25),
            dict({k: v for k, v in SPIRAL_FULL.items() if k != "max_gap"}, n_adc=4),
            [],
        ),
        (
            "ir_gre",
            ir_gre(P("ir.seq")),
            dict(
                ti=[0.05, 0.4],
                te=5e-3,
                tr=[1.0, 1.35],
                flip=20,
                slice_thickness=5e-3,
                min_slice_signal=0.99,
                min_inversion_spoil_cycles=2,
                min_spoil_cycles=2,
                matrix=(16, 16),
                fov=0.2,
                line_repeats=2,
                n_adc=32,
            ),
            [],
        ),
        # the 1 ms pulse of time-bandwidth product 2 excites a slice of FWHM 6.00 mm for a nominal 5 mm: on the edge of the 20 % rule, inside it by the profile step
        (
            "bssfp",
            bssfp(P("ssfp.seq")),
            dict(
                tr=8e-3,
                flip=40,
                balanced=True,
                rf_phase_cycle=180,
                te_half_tr=True,
                slice_thickness=5e-3,
                min_slice_signal=0.99,
                matrix=(16, 16),
                fov=0.2,
                line_repeats=1,
                n_adc=16,
            ),
            [],
        ),
        (
            "spin_echo",
            spin_echo(P("se.seq")),
            dict(SE_FULL, matrix=(16, 16), n_adc=16),
            [],
        ),
        (
            "spin_echo with equal z lobes outside the crushers",
            spin_echo(P("se_dw.seq"), n=4, z_lobe_cycles=20.0),
            dict(SE_FULL, n_adc=4),
            [],
        ),
        (
            "cpmg, echo on the window centre",
            cpmg(P("cpmg_w.seq"), echo_at_window_centre=True),
            echo_train,
            [],
        ),
        # the echo is 10 us (half a dwell) after the centre of the ADC window: no verdict without time_tol, waived here
        (
            "cpmg, echo on sample n//2",
            cpmg(P("cpmg.seq")),
            dict(echo_train, not_required=["time_tol"]),
            ["realized TE", "spin-echo time"],
        ),
        # the shortest slice rephaser runs at 31.67 of the 32 mT/m limit
        (
            "epi",
            p_epi,
            dict(
                te=0.02,
                flip=90,
                slice_thickness=5e-3,
                min_slice_signal=0.99,
                matrix=(16, 16),
                fov=0.22,
                epi=True,
                echo_spacing=float(info["echo_spacing"]),
                line_repeats=1,
                n_adc=16,
            ),
            ["margin"],
        ),
        (
            "epi, 2x oversampled with one extra sample at each end",
            p_os,
            dict(
                te=0.027,
                flip=90,
                slice_thickness=5e-3,
                min_slice_signal=0.99,
                matrix=(20, 20),
                fov=0.205,
                epi=True,
                kx_cover=(-10, 9),
                echo_spacing=float(info_os["echo_spacing"]),
                line_repeats=1,
                n_adc=20,
                max_grad=36,
                max_slew=140,
            ),
            [],
        ),
        (
            "half pulse on the plateau (two excitations, no ADC)",
            half_pulse(P("hp.seq")),
            dict(flip=30, not_required=["tr", "slice_thickness"]),
            [],
        ),
        # gre_line has no TR argument, no spoiler and one RF phase; its shortest slice rephaser ramps at 127.6 of the 130 T/m/s limit
        ("gre_line", gre_line(P("a.seq")), line, ["margin"]),
        (
            "gre_line, 2x oversampled with one extra sample at each end",
            gre_line(P("c.seq"), dwell=10e-6, oversample=2, extra=1),
            dict(line, kx_cover=(-7, 6)),
            ["margin"],
        ),
    ]
    return [(name, path, dict(limits, **kw), warns) for name, path, kw, warns in cases]


def test_correct_files_full_request(P):
    """Every correct fixture with every expectation that applies to it: no FAIL, nothing open, and only the WARN lines
    listed in correct_files with their reason."""
    cases = correct_files(P)
    for name, path, kw, warns in cases:
        rep, ch = measure(path, **kw)
        margin = "margin" in warns
        warns = [w for w in warns if w != "margin"]
        got = sorted(set(w[: len(x)] for w in warned(ch) for x in warns if w.startswith(x)))
        assert (
            not failed(ch)
            and rep["not_checked"] == []
            and len(warned(ch)) == len(warns)
            and got == sorted(warns)
            and bool(rep.get("margin_warnings")) == margin
        ), (name, failed(ch), rep["not_checked"], warned(ch), rep.get("margin_warnings"))
        ts = rep.get("through_slice", {})
        assert ts.get("signal_factor", 1.0) > 0.999, (name, ts)
    print(
        f"{len(cases)} correct files with every expectation that applies: no FAIL, nothing NOT CHECKED, through-slice factor > 0.999; "
        "WARN only for the CPMG fixture whose echo sits on sample n//2 (10 us after the centre of the ADC window; time_tol waived) and for a shortest rephaser within 2 % of a gradient "
        "limit (EPI 16 x 16, gre_line)"
    )


# every test of this file, in the order of definition
TESTS = [fn for name, fn in list(globals().items()) if name.startswith("test_") and callable(fn)]


def main():
    logging.getLogger("pypulseq").setLevel(logging.ERROR)
    args = sys.argv[1:]
    keep = "--keep-going" in args
    names = [a for a in args if not a.startswith("-")]
    unknown = [n for n in names if n not in [t.__name__ for t in TESTS]]
    if unknown:
        sys.exit(f"no such test: {unknown}; tests: {[t.__name__ for t in TESTS]}")
    bad = []
    with tempfile.TemporaryDirectory() as tmp:

        def P(f):
            return os.path.join(tmp, f)

        for t in TESTS:
            if names and t.__name__ not in names:
                continue
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    t(P)
                print(f"PASS {t.__name__}")
            except Exception as e:  # noqa: BLE001
                if not keep:
                    raise
                bad.append(t.__name__)
                print(f"FAIL {t.__name__}: {type(e).__name__}: {str(e)[:300]}")
    if bad:
        sys.exit(f"{len(bad)} test(s) failed: {bad}")
    print("all check_exported_seq tests passed")


if __name__ == "__main__":
    main()
