#!/usr/bin/env python3
"""Tests for qsm_lib (python test_qsm_lib.py, about 1 min on two cores; prints PASS or FAIL lines, exit status 1 on FAIL).
Part 1 (1 to 4): kernel against the analytic sphere, field mapping, the chain on a synthetic head. Part 2: units and
layout, reference region, B0 direction from the affine, the field check of run_pipeline, exit status of the self-test."""

import os
import subprocess
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _testkit import caught, raises, run_tests
from qsm_lib import (
    GAMMA_BAR_1H,
    b0_dir_from_affine,
    erode,
    field_from_chi,
    invert_cg_l2,
    invert_tkd,
    multiecho_field_hz,
    pdf_background,
    phase_misfit_fraction,
    ppm_per_hz,
    reference_to_roi,
    roi_means,
    run_pipeline,
    synthetic_head,
    vsharp,
)


# ---- Part 1. The numbers stay: the docstring of laplacian_unwrap in qsm_lib names test 4 of this file.
def test_1_dipole_kernel_against_sphere():
    """Dipole kernel against the analytic field of a uniformly magnetized sphere (independent of the FFT model):
    outside f = gamma B0 dchi (a^3 / 3 r^3)(3 cos^2 theta - 1); inside 0 (Lorentz-corrected kernel)."""
    vox = (1.0, 1.25, 1.5)
    b0 = np.array([0.3, 0.2, 0.93])
    b0 /= np.linalg.norm(b0)
    a = 10.0
    B0 = 3.0
    sh = (80, 72, 64)
    g = np.meshgrid(*[(np.arange(n) - n // 2) * v for n, v in zip(sh, vox)], indexing="ij")
    r = np.sqrt(sum(c**2 for c in g))
    chi = (r <= a).astype(float)
    unit = GAMMA_BAR_1H * B0 * 1e-6  # Hz per ppm
    f = field_from_chi(chi, vox, b0, B0) / unit
    cos = sum(c * bi for c, bi in zip(g, b0)) / np.maximum(r, 1e-9)
    f_an = (a**3 / (3 * np.maximum(r, 1e-9) ** 3)) * (3 * cos**2 - 1)
    shell = (r > 1.5 * a) & (r < 3 * a)
    rms_out = np.sqrt(np.mean((f[shell] - f_an[shell]) ** 2))
    mean_in = abs(np.mean(f[r < 0.7 * a]))
    # in units of the susceptibility step
    assert rms_out < 0.01 and mean_in < 0.01, (rms_out, mean_in)
    # the frequent error: B0 along the third array axis for an oblique slab
    f_wrong = field_from_chi(chi, vox, (0, 0, 1), B0) / unit
    assert np.abs(f_wrong[shell] - f_an[shell]).max() > 0.08
    return (
        f"dipole kernel (oblique B0, anisotropic voxels) matches the analytic sphere field: rms error {rms_out:.4f} of dchi outside"
        f" (field up to {np.abs(f_an[shell]).max():.2f}), inside mean {mean_in:.4f}; "
        "assuming B0 || third array axis for an oblique slab gives errors of half the field (detected)"
    )


def test_2_field_mapping():
    """Temporal and Laplacian field estimation with nonzero phase0 and wraps."""
    te = np.array([0.003, 0.0055, 0.008, 0.0125])
    yy = np.meshgrid(*[np.arange(n) for n in (32, 32, 16)], indexing="ij")
    # |f| < 1/(2 * 2.5 ms)
    f_true = 60 * np.sin(yy[0] / 9.0) + 40 * np.cos(yy[1] / 7.0) + 2.0 * yy[2]
    ph0 = 1.2 * np.sin(yy[1] / 6.0)
    phase = np.stack([np.angle(np.exp(1j * (ph0 + 2 * np.pi * f_true * t))) for t in te], -1)
    mag = np.ones(phase.shape)
    ft = multiecho_field_hz(mag, phase, te, (1, 1, 1), method="temporal")
    assert np.abs(ft - f_true).max() < 1e-6
    fl = multiecho_field_hz(mag, phase, te, (1, 1, 1), method="laplacian")
    inner = (slice(4, -4),) * 3
    d = (fl - f_true)[inner].ravel()
    X, Y, Z = [c[inner].ravel().astype(float) for c in yy]
    # harmonic quadratics
    H = np.stack([np.ones_like(X), X, Y, Z, X * Y, Y * Z, X * Z, X**2 - Y**2, Y**2 - Z**2], 1)
    res = d - H @ np.linalg.lstsq(H, d, rcond=None)[0]
    assert np.std(res) < 0.05 * np.std(f_true[inner])  # the difference is a smooth harmonic term
    f_big = 3 * f_true  # beyond 1/(2 dTE): temporal aliasing, spatial still exact
    phase = np.stack([np.angle(np.exp(1j * (ph0 + 2 * np.pi * f_big * t))) for t in te], -1)
    allm = np.ones(f_big.shape, bool)
    fs = multiecho_field_hz(mag, phase, te, (1, 1, 1), allm)
    ft = multiecho_field_hz(mag, phase, te, (1, 1, 1), allm, method="temporal")
    assert np.abs(fs - f_big).max() < 1e-6 and np.abs(ft - f_big).max() > 50, (
        np.abs(fs - f_big).max(),
        np.abs(ft - f_big).max(),
    )
    assert (
        phase_misfit_fraction(mag, phase, te, fs, allm) == 0
        and phase_misfit_fraction(mag, phase, te, ft, allm) > 0.05
    )
    return (
        "multiecho_field_hz: temporal unwrapping exact for short echo spacing; Laplacian result differs by a smooth term; "
        "field beyond 1/(2 dTE): spatial default exact; temporal aliases, misfit flags it"
    )


def test_3_pipeline_on_synthetic_head():
    """Full pipeline on a synthetic head with strong air and sinus fields, oblique B0 and anisotropic voxels."""
    h = synthetic_head()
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
    c = np.corrcoef(out["local_hz"][deep], h["local_hz"][deep])[0, 1]
    rm = roi_means(out["chi_ppm"], h["rois"], h["mask"])
    tm = roi_means(h["chi_ppm"], h["rois"], h["mask"])
    est = np.array([rm[k][0] for k in sorted(rm) if k != 5])
    tru = np.array([tm[k][0] for k in sorted(tm) if k != 5])
    slope = np.sum(est * tru) / np.sum(tru * tru)
    rc = np.corrcoef(est, tru)[0, 1]
    assert c > 0.9 and rc > 0.97 and 0.7 < slope < 1.1 and out["phase_misfit_fraction"] < 0.01, (
        c,
        rc,
        slope,
        out["phase_misfit_fraction"],
    )
    v_loc, v_valid = vsharp(out["field_hz"], h["mask"], h["voxel_size_mm"])
    cv = np.corrcoef(v_loc[deep], h["local_hz"][deep])[0, 1]
    return (
        f"pipeline (mask unwrap -> PDF -> CG-L2 -> CSF reference): deep local-field corr {c:.3f}, ROI corr {rc:.3f}, slope {slope:.2f}; "
        f"V-SHARP on the same field: deep corr {cv:.3f}; prefer PDF when air/sinus fields are strong"
    )


def test_4_laplacian_unwrap_loses_local_field():
    """Laplacian unwrapping loses the local field here; the misfit check flags it."""
    h = synthetic_head(
        shape=(52, 64, 36),
        voxel_size_mm=(1.7, 1.25, 2.4),
        b0_dir=(-0.43, -0.28, 0.86),
        te=(0.0032, 0.009, 0.0148, 0.0206),
        noise=0.02,
        seed=3,
    )
    deep = erode(h["mask"], h["voxel_size_mm"], 10)
    w = np.sqrt(np.mean(h["mag"] ** 2, -1)) * h["mask"]
    cc = {}
    for meth in ("laplacian", "spatial"):
        f = multiecho_field_hz(
            h["mag"], h["phase"], h["te"], h["voxel_size_mm"], h["mask"], method=meth
        )
        loc, _ = pdf_background(f, h["mask"], h["voxel_size_mm"], h["b0_dir"], weights=w / w.max())
        cc[meth] = (
            np.corrcoef(loc[deep], h["local_hz"][deep])[0, 1],
            phase_misfit_fraction(h["mag"], h["phase"], h["te"], f, h["mask"]),
        )
    assert (
        cc["spatial"][0] > 0.9
        and cc["spatial"][1] < 0.01
        and cc["laplacian"][0] < 0.7
        and cc["laplacian"][1] > 0.5
    ), cc
    return f"deep local-field corr and misfit, mask unwrap vs Laplacian: {cc}"


# ---- Part 2. Truth comes from closed forms typed here.
HERE = os.path.dirname(os.path.abspath(__file__))
# an imaging frequency in MHz and its field in tesla (constant of the module)
FREQ_MHZ = 85.0
B0_FREQ = FREQ_MHZ * 1e6 / GAMMA_BAR_1H


def small_head():
    """Smooth field 8 sin(x / 9 mm) Hz in a sphere of radius 16 mm, three echoes, wrapped phase with phase0 = 0.2 rad."""
    sh = (20, 18, 12)
    vox = (2.0, 2.0, 3.0)
    g = np.meshgrid(*[(np.arange(n) - n // 2) * v for n, v in zip(sh, vox)], indexing="ij")
    mask = np.sqrt(sum(c**2 for c in g)) < 16
    te = np.array([0.005, 0.010, 0.015])
    f = 8.0 * np.sin(g[0] / 9.0)
    ph = np.stack([np.angle(np.exp(1j * (0.2 + 2 * np.pi * f * t))) for t in te], -1)
    return np.ones(ph.shape), ph, te, mask, vox, f


def test_units_and_layout():
    mag, ph, te, mask, vox, f = small_head()
    z = np.zeros(mask.shape)
    b = (0.0, 0.0, 1.0)
    # the documented call
    assert np.abs(multiecho_field_hz(mag, ph, te, vox, mask) - f * mask).max() < 1e-6
    for fn in (
        lambda: multiecho_field_hz(mag, ph, te * 1e3, vox, mask),
        lambda: phase_misfit_fraction(mag, ph, te * 1e3, f, mask),
        lambda: run_pipeline(mag, ph, te * 1e3, mask, vox, b, 3.0),
    ):
        assert raises(fn, "seconds"), (
            "te in ms must raise a ValueError that names seconds (it scales field and chi by 1/1000 with a misfit of 0)"
        )
    for fn in (
        lambda: ppm_per_hz(FREQ_MHZ),
        lambda: invert_tkd(z, mask, vox, b, FREQ_MHZ),
        lambda: invert_cg_l2(z, mask, vox, b, FREQ_MHZ),
        lambda: field_from_chi(z, vox, b, FREQ_MHZ),
        lambda: run_pipeline(mag, ph, te, mask, vox, b, FREQ_MHZ),
    ):
        assert raises(fn, "tesla", "imaging_frequency_mhz"), (
            "a frequency in MHz given as b0_T must raise a ValueError that names tesla"
        )
    vm = tuple(v * 1e-3 for v in vox)  # voxel size in metres
    for fn in (
        lambda: invert_cg_l2(z, mask, vm, b, 3.0, n_iter=1),
        lambda: pdf_background(z, mask, vm, b, n_iter=1),
        lambda: vsharp(z, mask, vm, radii_mm=[6.0]),
    ):
        assert any("mm" in x for x in caught(fn)[1]), "a voxel size in metres must warn and name mm"
    assert caught(lambda: invert_cg_l2(z, mask, vox, b, 3.0, n_iter=1))[1] == []
    assert raises(
        lambda: multiecho_field_hz(np.moveaxis(mag, -1, 0), np.moveaxis(ph, -1, 0), te, vox),
        "echo",
        "LAST",
    )
    assert raises(lambda: multiecho_field_hz(mag, ph, te, vox, mask, method="Spatial"), "method")
    return "te in ms, B0 in MHz and the echo axis first raise a ValueError that names the unit or the layout; a voxel size in metres warns"


def test_field_strength_forms():
    k = 1e6 / (42.577478518e6 * 3.0)
    assert (
        ppm_per_hz(3.0) == k
        and ppm_per_hz(b0_t=3.0) == k
        and abs(ppm_per_hz(imaging_frequency_mhz=FREQ_MHZ) - 1 / FREQ_MHZ) < 1e-15
    )
    assert raises(
        lambda: ppm_per_hz(B0_FREQ, imaging_frequency_mhz=FREQ_MHZ), "exactly one"
    ) and raises(lambda: ppm_per_hz(), "exactly one")
    mag, ph, te, mask, vox, f = small_head()
    loc = f * mask
    a = invert_tkd(loc, mask, vox, (0, 0, 1), B0_FREQ)
    c = invert_tkd(loc, mask, vox, (0, 0, 1), imaging_frequency_mhz=FREQ_MHZ)
    assert np.allclose(a, c, rtol=1e-12, atol=0) and np.abs(a).max() > 0
    return f"ppm_per_hz and the inversions take b0_T in tesla (alias b0_t) or imaging_frequency_mhz: 1 / {FREQ_MHZ:g} ppm per Hz at {FREQ_MHZ:g} MHz"


def test_missing_reference_label():
    chi = np.arange(64, dtype=float).reshape(4, 4, 4)
    rois = np.zeros((4, 4, 4), int)
    rois[0] = 1
    rois[1] = 2
    cr, ref = reference_to_roi(chi, rois, 2)
    assert ref == 23.5 and np.array_equal(cr, chi - 23.5)  # mean of 16..31
    assert raises(lambda: reference_to_roi(chi, rois, 9), "reference_label"), (
        "a reference label that no voxel carries must raise a ValueError that names reference_label, not give a reference of 0.0"
    )
    inside = np.zeros((4, 4, 4), bool)
    inside[0] = True
    # the label lies outside the mask
    assert raises(lambda: reference_to_roi(chi, rois, 2, inside), "reference_label", "mask")
    mag, ph, te, mask, vox, f = small_head()
    lab = np.zeros(mask.shape, int)
    lab[10, 9, 6] = 3
    assert raises(
        lambda: run_pipeline(mag, ph, te, mask, vox, (0, 0, 1), 3.0, lab, 5), "reference_label"
    )
    assert raises(
        lambda: run_pipeline(mag, ph, te, mask, vox, (0, 0, 1), 3.0, reference_label=5), "rois"
    )
    return "a reference label without a voxel inside the mask is a ValueError in reference_to_roi and run_pipeline, not a reference of 0"


def test_b0_dir_from_affine():
    """Tilted, anisotropic, flipped grid. Closed form: the component of world z along array axis a is the z part of
    that axis' unit vector. Then the analytic sphere field in WORLD coordinates against field_from_chi."""

    def rot(axis, deg):
        c, s = np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))
        i, j = [(1, 2), (2, 0), (0, 1)][axis]
        R = np.eye(3)
        R[i, i] = c
        R[j, j] = c
        R[i, j] = -s
        R[j, i] = s
        return R

    R = rot(0, 20.0) @ rot(1, -30.0) @ rot(2, 10.0)
    vox = np.array([1.5, 2.0, 2.5])
    sh = (36, 30, 24)
    A = np.eye(4)
    A[:3, :3] = R @ np.diag(vox * [1, -1, 1])
    A[:3, 3] = [-12.0, 30.0, 7.5]  # second array axis flipped
    b = b0_dir_from_affine(A)
    expect = R[2] * [1, -1, 1]
    assert np.allclose(b, expect, atol=1e-12) and abs(np.linalg.norm(b) - 1) < 1e-12, (b, expect)
    assert np.allclose(
        b0_dir_from_affine(A, (0, 1, 0)), R[1] * [1, -1, 1], atol=1e-12
    ) and np.allclose(b0_dir_from_affine(A[:3, :3]), expect, atol=1e-12)
    assert (
        np.allclose(b0_dir_from_affine(np.diag([1.5, 2.0, 2.5, 1.0])), (0, 0, 1))
        and caught(lambda: b0_dir_from_affine(A))[1] == []
    )
    shear = A.copy()
    shear[:3, 1] += 0.2 * shear[:3, 0]
    assert any("orthogonal" in x for x in caught(lambda: b0_dir_from_affine(shear))[1])
    idx = np.stack(np.meshgrid(*[np.arange(n) - n // 2 for n in sh], indexing="ij"))
    P = np.einsum("ab,b...->a...", A[:3, :3], idx)  # world mm
    r = np.sqrt((P**2).sum(0))
    a = 9.0
    cos = P[2] / np.maximum(r, 1e-9)  # B0 along world z
    # per unit gamma B0 dchi
    f_an = np.where(r <= a, 0.0, a**3 / (3 * np.maximum(r, 1e-9) ** 3) * (3 * cos**2 - 1))
    shell = (r > 1.5 * a) & (r < 2.6 * a)
    unit = GAMMA_BAR_1H * 3.0 * 1e-6
    err = np.sqrt(
        np.mean((field_from_chi((r <= a).astype(float), vox, b, 3.0) / unit - f_an)[shell] ** 2)
    )
    err001 = np.sqrt(
        np.mean(
            (field_from_chi((r <= a).astype(float), vox, (0, 0, 1), 3.0) / unit - f_an)[shell] ** 2
        )
    )
    assert err < 0.01 < 5 * err < err001, (err, err001)
    mag, ph, te, mask, vox2, f = small_head()
    A2 = np.eye(4)
    A2[:3, :3] = R @ np.diag(vox2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        o1 = run_pipeline(mag, ph, te, mask, vox2, None, 3.0, affine=A2)
        o2 = run_pipeline(mag, ph, te, mask, vox2, R[2], 3.0)
    assert np.allclose(o1["b0_dir"], R[2], atol=1e-12) and np.allclose(
        o1["chi_ppm"], o2["chi_ppm"], rtol=1e-9, atol=1e-12
    )
    assert raises(lambda: run_pipeline(mag, ph, te, mask, vox2, None, 3.0), "b0_dir", "affine")
    return f"b0_dir_from_affine = third row of the direction cosines; sphere field on the tilted grid: rms error {err:.4f} of dchi with it, {err001:.3f} with (0, 0, 1)"


def test_pipeline_field_ok():
    mag, ph, te, mask, vox, f = small_head()
    out, w = caught(lambda: run_pipeline(mag, ph, te, mask, vox, (0, 0, 1), 3.0))
    assert out["field_ok"] is True and out["phase_misfit_fraction"] == 0 and w == [], (
        out["field_ok"],
        out["phase_misfit_fraction"],
        w,
    )
    assert np.abs(out["field_hz"] - f * mask).max() < 1e-6
    half = mask & (np.indices(mask.shape)[0] < mask.shape[0] // 2)
    bad = ph.copy()
    # half the mask holds noise, not signal
    bad[half] = np.random.default_rng(0).uniform(-np.pi, np.pi, bad[half].shape)
    res = []
    for name, x in (
        ("noise phase in half the mask", bad),
        ("phase left in stored units of pi / 1000", np.round(ph / np.pi * 1000)),
    ):
        out, w = caught(lambda: run_pipeline(mag, x, te, mask, vox, (0, 0, 1), 3.0))
        assert (
            out["field_ok"] is False
            and out["phase_misfit_fraction"] >= 0.01
            and any("phase_misfit_fraction" in t for t in w)
        ), (name, out["phase_misfit_fraction"], w)
        res.append(f"{name}: misfit {out['phase_misfit_fraction']:.2f}")
    return (
        "run_pipeline returns field_ok and warns at a misfit of 0.01 or more: clean phase True; "
        + "; ".join(res)
        + " -> False"
    )


def test_selftest_exit_status():
    def run(*args):
        r = subprocess.run(
            [sys.executable, "-I", "-B", os.path.join(HERE, "qsm_lib.py"), "--selftest", *args],
            capture_output=True,
            text=True,
            timeout=120,
        )
        return r.returncode, [l for l in r.stdout.splitlines() if l.strip()]

    grid = ("--shape", "24", "24", "16", "--voxel", "4", "4", "5")
    # echo spacing too long for the field: both comparisons fail
    rc, lines = run(*grid, "--te", "0.005", "0.045", "0.085")
    assert (
        rc == 1 and lines[-1].startswith("FAIL") and [l[:4] for l in lines[:2]] == ["FAIL", "FAIL"]
    ), (rc, lines)
    rc, good = run(*grid)
    assert (
        rc == 0
        and good[-1].startswith("PASS")
        and [l[:4] for l in good[:2]] == ["PASS", "PASS"]
        and "2 of 2" in good[-1]
    ), (rc, good)
    scale = [l for l in good if "chi scale relative to truth" in l]  # printed, not judged
    assert len(scale) == 1 and not scale[0].startswith(("PASS", "FAIL")), scale
    rc, lines = run(*grid, "--te", "4", "9", "14", "19")  # echo times in ms
    assert rc == 1 and lines[-1].startswith("FAIL") and "seconds" in lines[-1], (rc, lines[-1:])
    rc, lines = run(*grid, "--b0dir", "0", "0", "1")  # a misspelt option is not ignored
    assert rc == 1 and lines[-1].startswith("FAIL") and "--b0dir" in lines[-1], (rc, lines[-1:])
    # 589824 voxels: cropped, head whole
    rc, lines = run("--shape", "96", "96", "64", "--voxel", "4", "4", "5")
    assert (
        rc == 0
        and lines[0].startswith("NOTE")
        and "24 x 24 x 16" in lines[0]
        and lines[1:4] == good[:3]
    ), (rc, lines[:2])
    rc, lines = run(*grid, "--max-voxels", "5000")  # cropped into the head: said so
    assert (
        lines[0].startswith("WARN")
        and "cut" in lines[0]
        and lines[-1][:4] in ("PASS", "FAIL")
        and rc == (lines[-1][:4] == "FAIL")
    ), (rc, lines)
    return (
        "self-test: exit status 0 when both comparisons pass and 1 on FAIL (a comparison, te in ms, unknown option); the chi scale is "
        "printed without a verdict; verdict in the last line; large grids cropped and said so"
    )


if __name__ == "__main__":
    run_tests(
        [
            test_1_dipole_kernel_against_sphere,
            test_2_field_mapping,
            test_3_pipeline_on_synthetic_head,
            test_4_laplacian_unwrap_loses_local_field,
            test_units_and_layout,
            test_field_strength_forms,
            test_missing_reference_label,
            test_b0_dir_from_affine,
            test_pipeline_field_ok,
            test_selftest_exit_status,
        ],
        "PASS all qsm_lib tests passed (parts 1 and 2)",
    )
