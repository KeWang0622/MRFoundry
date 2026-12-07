"""Convention tests for mrfoundry_reconlib (python test_reconlib.py). Every test prints PASS, FAIL or SKIPPED."""

import ast
import contextlib
import io
import os
import subprocess
import sys
import warnings

import numpy as np

try:
    import sigpy  # nufft_least_squares needs it; its tests are skipped without it
except ImportError:
    sigpy = None

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mrfoundry_reconlib as rl  # noqa: E402

_failed = []


def check(name, fn):
    """Run one test and print PASS, FAIL with the reason, or SKIPPED with the reason that the test returns."""
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            skipped = fn()
    except Exception as e:
        _failed.append(name)
        print("FAIL %s: %s: %s" % (name, type(e).__name__, str(e)[:160]))
    else:
        print("SKIPPED %s: %s" % (name, skipped) if skipped else "PASS " + name)


def said(fn, *a, **k):
    """(result, printed text, warning texts) of one call; a line that the helpers print once per process is
    printed again."""
    rl._SAID.clear()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = fn(*a, **k)
    return out, buf.getvalue(), [str(x.message) for x in w]


def raises(fn, *a, **k):
    """Message of the ValueError that the call raises."""
    try:
        fn(*a, **k)
    except ValueError as e:
        return str(e)
    raise AssertionError("no ValueError: a result was returned")


def forward(m, kxy, fov_m, f_hz, t, sign):
    """Explicit signal sum, written apart from the helpers: s_j = sum_r m(r) exp(-2 pi i k_j.r) exp(sign 2 pi i f(r) t_j)."""
    ny_, nx_ = m.shape
    ry, rx = np.meshgrid(
        (np.arange(ny_) - ny_ // 2) * fov_m / ny_,
        (np.arange(nx_) - nx_ // 2) * fov_m / nx_,
        indexing="ij",
    )
    out = np.empty(len(kxy), complex)
    for a in range(0, len(kxy), 300):
        b = slice(a, a + 300)
        cycles = (
            sign * t[b, None] * f_hz.ravel() - kxy[b, :1] * rx.ravel() - kxy[b, 1:] * ry.ravel()
        )
        out[b] = np.exp(2j * np.pi * cycles) @ m.ravel()
    return out


def mag_err(a, ref, reg):
    """||a| - |ref|| / |ref| inside reg."""
    return float(np.linalg.norm((np.abs(a) - np.abs(ref))[reg]) / np.linalg.norm(np.abs(ref)[reg]))


def cerr(a, ref):
    """|s a - ref| / |ref| with the complex scale s that fits a to ref."""
    s = np.vdot(a.ravel(), ref.ravel()) / np.vdot(a.ravel(), a.ravel())
    return float(np.linalg.norm(s * a - ref) / np.linalg.norm(ref))


# ---- object on a Cartesian grid ----
n = 24
fov = 0.2
rng = np.random.default_rng(0)
img = np.zeros((n, n))
img[5:9, 3:7] = 1
img[15:18, 14:20] = 0.6
img[2, 20] = 2.0
j, i = np.mgrid[0:n, 0:n]
k = np.stack([(i - n // 2) / fov, (j - n // 2) / fov], -1)

# ---- spiral data of a second object with a known field map (exact encoding); every draw from rng is made here ----
n2 = 32
fov2 = 0.2
obj2 = np.zeros((n2, n2))
obj2[6:14, 5:12] = 1.0
obj2[18:27, 16:26] = 0.7
obj2[3, 25] = 2.0
yy2, xx2 = np.mgrid[0:n2, 0:n2] / n2 - 0.5
fmap = 140 * (xx2 + 0.6 * yy2**2 - 0.2)  # Hz, smooth
ns = 2400
tt = np.arange(ns) * 5e-6
kmax = n2 / (2 * fov2)
turns = n2 / 2 * 1.3
th = 2 * np.pi * turns * np.sqrt(np.arange(ns) / ns)
kk = np.stack(
    [
        kmax * np.sqrt(np.arange(ns) / ns) * np.cos(th),
        kmax * np.sqrt(np.arange(ns) / ns) * np.sin(th),
    ],
    -1,
)
t_from_exc = 3e-3 + tt
clean2 = (
    rl.offres_encoding(kk, t_from_exc, fmap, fov2, phase_sign=-1).astype(complex) @ obj2.ravel()
)
data2 = clean2 + 0.002 * np.abs(clean2).max() * (rng.normal(size=ns) + 1j * rng.normal(size=ns))
# linear field (Hz) inside the second object, without and with noise
lin = 40 + 3.0 * (np.arange(n2)[None, :] - 10) - 2.0 * (np.arange(n2)[:, None] - 12) + 0 * obj2
w2 = (obj2 > 0).astype(float)
noisy_f = lin + rng.normal(0, 2.0, lin.shape)


def t_cartesian():
    rec = rl.cartesian_image(rl.direct_dft(img, k, fov))
    assert np.allclose(rec.real, img, atol=1e-9) and abs(rec.imag).max() < 1e-9


check("cartesian_image matches direct DFT (orientation and centring)", t_cartesian)


def t_nufft_consistent():
    if sigpy is None:
        return "sigpy is not installed"
    ang = np.arange(40) * np.deg2rad(111.246117975)
    r = (np.arange(48) - 24) / fov
    kr = np.stack([np.outer(np.cos(ang), r), np.outer(np.sin(ang), r)], -1)
    sr = rl.direct_dft(img, kr, fov)
    est = rl.nufft_least_squares(sr, kr, fov, (n, n), lamda=1e-6, max_iter=300)[0]
    pred = rl.direct_dft(est, kr, fov)
    e = np.linalg.norm(pred - sr) / np.linalg.norm(sr)
    c = np.corrcoef(abs(est).ravel(), img.ravel())[0, 1]
    assert e < 0.02 and c > 0.95, (e, c)
    print("     data residual %.2e, image corr %.3f" % (e, c))


check("nufft_least_squares consistent with direct DFT", t_nufft_consistent)


def t_offres():
    oracle, _ = rl.offres_least_squares(
        clean2, kk, t_from_exc, fmap, fov2, phase_sign=-1, lamda=1e-2
    )
    corr, _ = rl.offres_least_squares(data2, kk, t_from_exc, fmap, fov2, phase_sign=-1, lamda=1e-2)
    nocorr, _ = rl.offres_least_squares(data2, kk, t_from_exc, 0 * fmap, fov2, lamda=1e-2)
    wrong, _ = rl.offres_least_squares(data2, kk, t_from_exc, fmap, fov2, phase_sign=+1, lamda=1e-2)
    errors = tuple(cerr(v, oracle) for v in (corr, nocorr, wrong))
    assert errors[0] < 0.05 and errors[1] > 0.3 and errors[2] > 0.3, errors
    print(
        "     complex NRMSE vs the noise-free exact reconstruction %.3f (no field %.2f, wrong phase sign %.2f)"
        % errors
    )


check(
    "offres_least_squares with the known field map: close to the noise-free reconstruction; far from it without the map or with the wrong phase sign",
    t_offres,
)


def t_smooth_plane():
    s1 = rl.smooth_field(np.where(w2 > 0, lin, 0.0), w2, 1.5)
    s0 = rl.smooth_field(np.where(w2 > 0, lin, 0.0), w2, 1.5, order=0)
    e1 = np.abs(s1 - lin)[w2 > 0].max()
    e0 = np.abs(s0 - lin)[w2 > 0].max()
    assert e1 < 1e-3 and e0 > 1.0, (e1, e0)
    sn = rl.smooth_field(np.where(w2 > 0, noisy_f, 0.0), w2, 1.0)
    assert np.std((sn - lin)[w2 > 0]) < 0.75 * np.std((noisy_f - lin)[w2 > 0])
    print(
        "     plain weighted mean off by %.1f Hz; noise SD reduced %.2fx"
        % (e0, np.std((noisy_f - lin)[w2 > 0]) / np.std((sn - lin)[w2 > 0]))
    )


check(
    "smooth_field (local plane): a linear field is exact at the edges, the plain weighted mean is not; noise SD reduced",
    t_smooth_plane,
)


# ---- units, field-map chain, sampling support, default iterations ----
def t_chain():
    sys.path.insert(1, os.path.join(HERE, "..", "..", "mri-hardware", "scripts"))
    try:
        from mrfoundry_hwlib import fieldmap_multiecho
    except ImportError:
        return "mri-hardware is not installed next to this skill"
    n3 = 24
    fov3 = 0.2
    o3 = np.zeros((n3, n3))
    o3[4:11, 4:10] = 1.0
    o3[13:20, 11:19] = 0.7
    o3[3, 18] = 2.0
    reg = o3 > 0
    gy, gx = np.mgrid[0:n3, 0:n3] / n3 - 0.5
    f3 = 160 * gx - 400 * gy**2 + 60  # Hz
    ns3 = 1100
    u = np.arange(ns3) / ns3
    th3 = 2 * np.pi * (n3 / 2 * 1.25) * np.sqrt(u)
    k3 = n3 / (2 * fov3) * np.sqrt(u)[:, None] * np.stack([np.cos(th3), np.sin(th3)], -1)
    t3 = 1.8e-3 + np.arange(ns3) * 6e-6
    te = np.array([5.0e-3, 6.5e-3, 8.0e-3])
    rs = np.random.default_rng(3)
    for data_sign in (+1, -1):  # sign of the precession phase in this data set
        # images [y, x, echo] of the same system
        echoes = np.stack([o3 * np.exp(data_sign * 2j * np.pi * f3 * e) for e in te], -1)
        # not defined where there is no signal
        f_raw = fieldmap_multiecho(np.angle(echoes), te, np.abs(echoes))
        f_map = rl.smooth_field(f_raw, np.abs(echoes[..., 0]) ** 2, 1.0)
        f_err = np.abs(f_map - data_sign * f3)[reg].max()
        f_span = np.ptp(f3[reg])
        assert np.all(np.isfinite(f_map)) and f_err < 0.015 * f_span, (f_err, f_span)
        d = forward(o3, k3, fov3, f3, t3, data_sign)
        d = d + 0.002 * np.abs(d).max() * (rs.normal(size=ns3) + 1j * rs.normal(size=ns3))
        fixed = rl.offres_least_squares(d, k3, t3, f_map, fov3, phase_sign=+1, lamda=1e-2)[0]
        plain = rl.offres_least_squares(d, k3, t3, 0 * f_map, fov3, phase_sign=+1, lamda=1e-2)[0]
        other = rl.offres_least_squares(d, k3, t3, f_map, fov3, phase_sign=-1, lamda=1e-2)[0]
        e = [mag_err(v, o3, reg) for v in (fixed, plain, other)]
        assert e[0] < 0.5 * e[1] and e[2] > e[1], (
            "data sign %+d: corrected %.3f, uncorrected %.3f, phase_sign=-1 %.3f"
            % ((data_sign,) + tuple(e))
        )
        assert "NaN" in raises(
            rl.offres_least_squares, d, k3, t3, np.where(reg, f_map, np.nan), fov3, phase_sign=+1
        )
        print(
            "     data sign %+d: fieldmap_multiecho -> smooth_field (map error %.2f Hz of a %.0f Hz span) -> offres_least_squares(phase_sign=+1): error %.3f (no correction %.3f, phase_sign=-1 %.3f)"
            % ((data_sign, f_err, f_span) + tuple(e))
        )


check(
    "field map from the image phase, then offres_least_squares(..., phase_sign=+1): better than no correction for both data signs; a NaN map raises",
    t_chain,
)


def t_smooth_nan():
    w = ((xx2 * n2) ** 2 + (yy2 * n2 + 1) ** 2 < 100).astype(float)
    lin2 = 3.0 * xx2 * n2 - 2.0 * yy2 * n2
    out = rl.smooth_field(np.where(w > 0, lin2, np.nan), w, 1.0)
    assert np.all(np.isfinite(out)) and np.abs(out - lin2)[w > 0].max() < 1e-3, (
        "NaN fraction %.2f" % np.isnan(out).mean()
    )
    bad = np.where(w > 0, lin2, 0.0)
    bad[n2 // 2, n2 // 2] = np.nan
    assert "positive" in raises(rl.smooth_field, bad, w, 1.0)


check(
    "smooth_field ignores NaN where the weight is zero and raises for NaN at a positive weight",
    t_smooth_nan,
)


def t_units():
    assert "cycles" in raises(rl.direct_dft, img, 2 * np.pi * k, fov)  # rad/m
    assert "metres" in raises(rl.direct_dft, img, k, 1000 * fov)  # field of view in mm
    # times in ms
    assert "seconds" in raises(rl.offres_encoding, kk, 1e3 * t_from_exc, fmap, fov2, phase_sign=-1)
    # 1/mm: no image from such samples
    assert "cycles" in raises(rl.offres_encoding, kk / 1000, t_from_exc, fmap, fov2, phase_sign=-1)
    out, _, w = said(rl.direct_dft, img, k * fov, fov)  # grid units: could be low-resolution data
    assert out.shape == k.shape[:-1] and any("grid units" in x for x in w), w
    assert not said(rl.direct_dft, img, k, fov)[2]
    # one sample at k = 0 is a valid forward call
    assert np.isclose(rl.direct_dft(img, np.zeros((1, 2)), fov)[0], img.sum())
    assert np.allclose(
        rl.direct_dft(img, 2 * np.pi * k, fov, check_units=False),
        forward(
            img.astype(complex),
            2 * np.pi * k.reshape(-1, 2),
            fov,
            0 * img,
            np.zeros(k.size // 2),
            1,
        ).reshape(n, n),
    )


check(
    "non-Cartesian helpers raise for k in rad/m, field of view in mm, times in ms, k in 1/mm; warn for grid units; check_units=False overrides",
    t_units,
)


def t_support():
    ang = np.pi * np.arange(60) / 60
    r = (np.arange(48) - 24) / 48 * (n / fov)
    disc = rl.kspace_support(
        np.stack([np.outer(np.cos(ang), r), np.outer(np.sin(ang), r)], -1), fov, (n, n)
    )
    assert abs(disc["unsampled_fraction"] - (1 - np.pi / 4)) < 0.04 and disc["n_cells"] == n * n, (
        disc
    )
    grid = rl.kspace_support(k, fov, (n, n))
    assert (
        grid["unsampled_fraction"] == 0
        and grid["largest_gap_cells"] == 0
        and grid["n_samples"] == n * n
    ), grid
    few = rl.kspace_support(
        np.stack([np.outer(np.cos(ang[::6]), r), np.outer(np.sin(ang[::6]), r)], -1), fov, (n, n)
    )
    assert (
        few["unsampled_fraction"] > 0.4 and few["largest_gap_cells"] > disc["largest_gap_cells"]
    ), few


check(
    "kspace_support: a full radial disc leaves 1 - pi/4 of the grid cells unsampled, a full grid none, 10 spokes more than 40 %",
    t_support,
)


def t_offres_warn():
    w = said(
        rl.offres_least_squares,
        data2,
        kk,
        t_from_exc,
        fmap,
        fov2,
        phase_sign=-1,
        lamda=1e-2,
        n_iter=3,
    )[2]
    assert any("n_iter = 3 reached" in x for x in w), w
    assert not said(
        rl.offres_least_squares, data2, kk, t_from_exc, fmap, fov2, phase_sign=-1, lamda=1e-2
    )[2]


check(
    "offres_least_squares warns when n_iter ends the loop above tol, and is silent when tol ends it",
    t_offres_warn,
)


def t_nufft_default():
    if sigpy is None:
        return "sigpy is not installed"
    ang = np.arange(30) * np.deg2rad(111.246117975)  # golden-angle increment
    r = (np.arange(48) - 24) / 48 * (n / fov)
    kq = np.stack([np.outer(np.cos(ang), r), np.outer(np.sin(ang), r)], -1)
    sq = forward(
        img.astype(complex), kq.reshape(-1, 2), fov, 0 * img, np.zeros(kq.size // 2), 1
    ).reshape(kq.shape[:-1])
    rs = np.random.default_rng(4)
    noisy_s = sq + 0.03 * np.abs(sq).max() * (
        rs.normal(size=sq.shape) + 1j * rs.normal(size=sq.shape)
    )

    def err(v):
        return float(np.linalg.norm(v - img) / np.linalg.norm(img))

    (xd, _), txt, w = said(rl.nufft_least_squares, noisy_s, kq, fov, (n, n))
    grid = {
        lam: err(rl.nufft_least_squares(noisy_s, kq, fov, (n, n), lamda=lam)[0])
        for lam in (1e-2, 1e-1, 1.0, 10.0)
    }
    long_run = err(rl.nufft_least_squares(noisy_s, kq, fov, (n, n), lamda=1e-5, max_iter=200)[0])
    assert err(xd) <= 1.2 * min(grid.values()), (
        "default %.3f, lamda grid %s, lamda=1e-5 with 200 iterations %.3f"
        % (err(xd), {a: round(b, 3) for a, b in grid.items()}, long_run)
    )
    assert any("no sample" in x and "%" in x for x in w), w
    it = int(txt.split("iterate ")[1].split(" of")[0])
    assert np.array_equal(xd, rl.nufft_least_squares(noisy_s, kq, fov, (n, n), max_iter=it)[0])
    assert said(rl.nufft_least_squares, noisy_s, kq, fov, (n, n), lamda=1.0)[1] == ""
    print(
        "     radial, noise 0.03: default error %.3f at iterate %d (best lamda on the grid %.3f; lamda=1e-5 with 200 iterations %.3f)"
        % (err(xd), it, min(grid.values()), long_run)
    )
    clean, txt, _ = said(rl.nufft_least_squares, sq, kq, fov, (n, n))
    assert np.array_equal(
        clean[0], rl.nufft_least_squares(sq, kq, fov, (n, n), lamda=1e-5, max_iter=200)[0]
    ), txt


check(
    "nufft_least_squares without lamda and max_iter: error within 1.2x of the best lamda, the unsampled share is named, noise-free data give the 200-iteration result",
    t_nufft_default,
)


def t_field_residual():
    gy, gx = np.mgrid[0:n2, 0:n2]
    w = ((gx - 16) ** 2 + (gy - 15) ** 2 < 14**2).astype(float)
    field = (
        40
        + 3.0 * (gx - 10)
        - 2.0 * (gy - 12)
        + 30 * np.exp(-((gx - 20) ** 2 + (gy - 12) ** 2) / (2 * 2.0**2))
    )  # plane + a local feature
    raw = field + np.random.default_rng(1).normal(0, 4.0, field.shape)
    wide = rl.field_smoothing_residual(raw, rl.smooth_field(raw, w, 3.0), 4.0, 4, w)
    fine = rl.field_smoothing_residual(raw, rl.smooth_field(raw, w, 0.75), 4.0, 4, w)
    assert wide["flagged"] and wide["max_abs_z"] > wide["z_limit"] > 3 and not fine["flagged"], (
        wide["max_abs_z"],
        fine["max_abs_z"],
        wide["z_limit"],
    )
    # the block that holds the feature
    assert np.unravel_index(np.nanargmax(np.abs(wide["z"])), wide["z"].shape) == (12 // 4, 20 // 4)
    assert "finite" in raises(
        rl.field_smoothing_residual, np.where(w > 0, np.nan, raw), raw, 4.0, 4, w
    )
    print(
        "     sigma 3.0 voxels: max |z| %.1f above the limit %.1f (true field error up to %.0f Hz at 4 Hz noise); sigma 0.75: max |z| %.1f"
        % (
            wide["max_abs_z"],
            wide["z_limit"],
            np.abs(rl.smooth_field(raw, w, 3.0) - field)[w > 0].max(),
            fine["max_abs_z"],
        )
    )


check(
    "field_smoothing_residual flags a smoothing that removes a local field feature and passes a narrow one",
    t_field_residual,
)


def t_api():
    path = os.path.join(HERE, "mrfoundry_reconlib.py")
    names = [
        m.name
        for m in ast.parse(open(path).read()).body
        if isinstance(m, ast.FunctionDef) and not m.name.startswith("_")
    ]

    def api(*a):
        return subprocess.run(
            [sys.executable, "-B", path, "--api"] + list(a), capture_output=True, text=True
        ).stdout

    out = api()
    assert (
        "cycles/m" in out
        and "seconds" in out
        and "phase_sign" in out
        and "plain sum" in out
        and len(out) <= 10000
    ), len(out)
    for m in names:
        blk = out.split("\n" + m + "(")[1].split("\n")[1:]
        first = [
            l
            for l in blk[: [i for i, l in enumerate(blk) if not l.startswith("    ")][0]]
            if "[more:" not in l
        ]
        assert "->" in " ".join(first) and first[-1].rstrip().endswith((".", ")")), (m, first)
    one = api("offres_least_squares")
    assert "phase_sign=+1" in one and "excitation" in one and "[not described" not in api(*names)


check(
    "--api: units and sign convention in the module text, every function says what it returns, offres_least_squares states sign and time origin",
    t_api,
)

if _failed:
    print("%d test(s) FAILED" % len(_failed))
    sys.exit(1)
print("all reconlib tests passed")
