"""Tests for recover_check (python test_recover_check.py, about 10 s).

Toy deliveries are written into a temporary folder: an input folder, an entrypoint with its own small fit (no code
of recover_check), the map it delivers, and a declaration. The signals of the toy inputs are written out here with
numpy formulas; the fits are log-linear or grid-search fits of a few lines.
"""

import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qmri_fit  # noqa: E402
import recover_check as rc  # noqa: E402
import spectrum_fit  # noqa: E402

HEAD = """import argparse, json
from pathlib import Path
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('--inputs'); ap.add_argument('--out'); a = ap.parse_args()
inp, out = Path(a.inputs), Path(a.out); out.mkdir(parents=True, exist_ok=True)
"""
TE_READ = "np.asarray(json.loads((inp / 'protocol.json').read_text())['te_list'], float)"


def decay_fit(
    times=TE_READ,
    save="np.save(out / 't2.npy', t2)",
    load="np.load(inp / 'echoes.npy')",
    fill="0.0",
    fit="loglin",
):
    """Entrypoint text: T2 from magnitude echoes [..., echo]; log-linear, or least squares on the squared signal with its floor."""
    fits = {
        "loglin": """A = np.stack([np.ones_like(te), -te], 1)
rate = np.linalg.lstsq(A, np.log(np.maximum(s[mask], 1e-9)).T, rcond=None)[0][1]
""",
        "floor": """sigma = float(json.loads((inp / 'protocol.json').read_text())['noise_sigma'])
y = s[mask] ** 2 - 2 * sigma ** 2                                    # E[M^2] = S^2 + 2 sigma^2: no floor left
best = np.full(len(y), np.inf); rate = np.zeros(len(y))
for r in np.geomspace(0.05 / te[-1], 5 / te[0], 400):                # least squares on y = A exp(-2 r t), A in closed form
    e = np.exp(-2 * r * te); sse = ((y - np.outer(y @ e / (e @ e), e)) ** 2).sum(1); upd = sse < best; best[upd] = sse[upd]; rate[upd] = r
""",
    }
    return (
        HEAD
        + f"""s = np.asarray({load}, float)
te = {times}
mask = s[..., 0] > 0.2 * s[..., 0].max()
{fits[fit]}t2 = np.full(mask.shape, {fill}); t2[mask] = 1.0 / np.maximum(rate, 1e-12)
{save}
"""
    )


RECOVERY_FIT = (
    HEAD
    + """s = np.moveaxis(np.load(inp / 'ir.npy').astype(float), 0, -1)       # stored [ti, y, x]
ti = np.load(inp / 'ti_s.npy').astype(float)
mask = np.abs(s).max(-1) > 0.2 * np.abs(s).max(); y = s[mask]
grid = np.geomspace(ti.min() / 4, ti.max() * 4, 240); best = np.full(len(y), np.inf); t1 = np.zeros(len(y))
for k in KS:                                                         # magnitude data: the first k samples are negative
    z = y.copy(); z[:, :k] *= -1
    for T in grid:
        B = np.stack([np.ones_like(ti), -np.exp(-ti / T)], 1)
        sse = ((z - z @ np.linalg.pinv(B).T @ B.T) ** 2).sum(1); upd = sse < best; best[upd] = sse[upd]; t1[upd] = T
r1 = np.full(mask.shape, np.nan, np.float32); r1[mask] = 1.0 / t1
np.save(out / 'r1.npy', r1)
"""
)


def adc_fit(save="d", log="np.log"):
    """Entrypoint text: ADC in um2/ms from magnitude images [b, y, x] and b-values (s/mm2) of one .npz file."""
    return (
        HEAD
        + f"""z = np.load(inp / 'dwi.npz'); s = z['dwi'].astype(float); b = z['bvals'].astype(float)
mask = s[0] > 0.15 * s[0].max(); A = np.stack([np.ones_like(b), -b], 1)
d = np.full(mask.shape, np.nan, np.float32)
d[mask] = np.linalg.lstsq(A, {log}(np.maximum(s[:, mask], 1e-9)), rcond=None)[0][1] * 1e3
np.savez(out / 'maps.npz', adc={save}, mask=mask)
"""
    )


def phantom(shape, values, seed=0):
    """Map with three values inside an off-centre ellipse (ellipsoid), 0 outside."""
    g = np.meshgrid(*[np.arange(n) for n in shape], indexing="ij")
    body = sum(((x - 0.47 * n) / (0.42 * n)) ** 2 for x, n in zip(g, shape)) < 1
    part = (g[-1] > 0.6 * shape[-1]).astype(int) + (
        (g[-1] <= 0.6 * shape[-1]) & (g[0] > 0.55 * shape[0])
    ) * 2
    return np.where(body, np.asarray(values, float)[part], 0.0), np.random.default_rng(seed)


def magnitude(clean, sd, rng):
    return np.abs(
        clean + sd * rng.normal(size=clean.shape) + 1j * sd * rng.normal(size=clean.shape)
    )


def deliver(ws, script, declaration, files, delivered=None):
    """Write a toy workspace: inputs, entrypoint fit.py, declaration; run the entrypoint once to make the delivered map."""
    (ws / "inputs").mkdir(parents=True)
    for name, obj in files.items():
        if name.endswith(".json"):
            (ws / "inputs" / name).write_text(json.dumps(obj))
        elif name.endswith(".npz"):
            np.savez(ws / "inputs" / name, **obj)
        else:
            np.save(ws / "inputs" / name, obj)
    (ws / "fit.py").write_text(script)
    if delivered:
        r = subprocess.run(
            [sys.executable, "-I", "-B", "fit.py", "--inputs", "inputs", "--out", "."],
            cwd=ws,
            capture_output=True,
            text=True,
        )
        assert r.returncode == 0 and (ws / delivered).exists(), r.stderr
    return dict(
        declaration, entrypoint="python fit.py --inputs {inputs} --out {out}", inputs="inputs"
    )


def decay_case(
    ws,
    script,
    t2=(60.0, 80.0, 110.0),
    sd=5.0,
    shape=(32, 40),
    te=np.arange(1, 9) * 10.0,
    unit="ms",
    key="te_list",
    **decl,
):
    """Toy T2 delivery: magnitude echoes [y, x, echo] (float32), echo times in protocol.json under `key`, map t2.npy."""
    truth, rng = phantom(shape, t2)
    sig = 1000.0 * np.exp(-te / np.where(truth > 0, truth, 1.0)[..., None]) * (truth > 0)[..., None]
    files = {
        "echoes.npy": magnitude(sig, sd, rng).astype(np.float32),
        "protocol.json": {key: te.tolist(), "noise_sigma": sd},
    }
    d = {
        "model": "decay",
        "estimate": "time",
        "signal": {"file": "echoes.npy", "key": None, "axis": -1, "kind": "magnitude"},
        "protocol": {"file": "protocol.json", "key": key, "unit": unit},
        "result": {"file": "t2.npy", "key": None, "unit": unit, "delivered": "t2.npy"},
        "noise_sigma": sd,
        "tol_rel": 0.05,
    }
    d.update(decl)
    return deliver(ws, script, d, files, delivered="t2.npy")


def check(decl, ws):
    """(exit status, lines) of the check, and no folder left in the temporary directory."""
    status, lines = rc.run_check(decl, root=ws)
    left = os.listdir(tempfile.gettempdir())
    assert not left, f"run folders left behind: {left}"
    return status, lines


def line(lines, start):
    return next((l for l in lines if l.startswith(start)), "")


def command_line(decl, ws):
    """(exit status, printed text) of main on the declaration, written to ws/bad.json, with ws as the root."""
    (ws / "bad.json").write_text(json.dumps(decl))
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        st = rc.main([str(ws / "bad.json"), "--root", str(ws)])
    return st, buf.getvalue()


def test_forward_models():
    t = np.array([0.0, 0.013, 0.05, 0.2])
    T = 0.08
    assert (
        abs(rc.signal_decay(T * np.log(2), T, 3.0) - 1.5) < 1e-12
        and rc.signal_decay(0.0, T, 3.0) == 3.0
    )
    assert np.allclose(
        rc.signal_decay(0.01 * np.arange(1, 7), T),
        qmri_fit.epg_cpmg(6, 0.01, T, refocus_deg=180.0),
        rtol=1e-9,
        atol=0,
    )
    assert np.allclose(
        rc.signal_decay(t, T, 3.0),
        qmri_fit.ernst_signal(90.0, 1e9, 1.0, te=t, t2=T, m0=3.0),
        rtol=1e-9,
        atol=0,
    )
    ti = np.array([0.05, 0.3, 0.9, 2.5])
    t1 = 1.1
    a, b = 1.3, 1.3 * (1 + 0.9 * (1 - np.exp(-4.0 / t1)))
    assert (
        abs(rc.signal_recovery(t1 * np.log(2), t1, 1.0, 2.0)) < 1e-12
        and abs(rc.signal_recovery(0.0, t1, a, b) - (a - b)) < 1e-12
    )
    assert abs(rc.signal_recovery(1e3 * t1, t1, a, b) - a) < 1e-12
    assert np.allclose(
        rc.signal_recovery(ti, t1, a, b),
        qmri_fit.ir_signal(ti, t1, m0=1.3, inversion_efficiency=0.9, recovery=4.0),
        rtol=1e-9,
        atol=1e-12,
    )
    bv = np.array([0.0, 200.0, 600.0, 1000.0])
    D = 1.1e-3
    assert abs(rc.signal_adc(np.log(2) / D, D, 7.0) - 3.5) < 1e-12
    assert abs(spectrum_fit.adc_fit(rc.signal_adc(bv, D, 7.0)[None], bv)[0] - D) < 1e-9 * D
    w = spectrum_fit.fit_weights(
        rc.signal_adc(bv, D, 2.5)[None], bv, [D, 2 * D], normalize_b0=False
    )
    assert np.allclose(w, [[2.5, 0.0]], atol=1e-9)
    print(
        "PASS forward models: decay, recovery and adc equal the closed forms and the signal equations of qmri_fit / spectrum_fit to 1e-9"
    )


def test_regions():
    for shape in [(40,), (24, 24), (24, 30), (12, 12, 12), (10, 14, 12)]:
        g = np.meshgrid(*[(np.arange(n) - (n - 1) / 2) / (n / 2) for n in shape], indexing="ij")
        # symmetric supports: the hard case
        for support in (np.ones(shape, bool), sum(x**2 for x in g) <= 0.9):
            lab = rc.planted_regions(support.astype(float))
            k = lab.max()
            sizes = np.bincount(lab[support])[1:]
            assert (
                k == (4 if len(shape) == 3 else 3)
                and lab.min() == 1
                and sizes.min() > 0
                and sizes.max() > 1.2 * sizes.min()
            )
            for tr in rc._transforms(len(shape))[1:]:
                if tuple(shape[p] for p in tr[0]) != shape:
                    continue
                moved = rc._apply(lab, tr)
                assert np.mean((moved != lab)[support]) > 0.2, (shape, tr)
                assert [
                    int(np.bincount(lab[(moved == r) & support], minlength=k + 1).argmax())
                    for r in range(1, k + 1)
                ] != list(range(1, k + 1)), (shape, tr)
    w = np.zeros((20, 30))
    w[12:, 20:] = 1.0
    lab = rc.planted_regions(w)  # all weight in one corner: every region still has some
    assert all(w[lab == r].sum() > 0 for r in (1, 2, 3))
    print(
        "PASS planted regions: unequal sizes; every flip and axis permutation of a symmetric object moves more than a fifth of it "
        "and the majority of a region; an object in a corner still gets every region"
    )


def test_decay(tmp):
    t0 = time.time()
    st, ln = check(decay_case(tmp / "right64", decay_fit(), shape=(64, 64)), tmp / "right64")
    dt = time.time() - t0
    assert (
        st == 0
        and ln[-1].startswith("RECOVERY PASS")
        and ln[0].startswith("READ")
        and "PLANTED 3 regions" in ln[0]
    ), ln
    assert all(
        line(ln, f"PASS {k}") for k in ("orientation", "factor", "bias", "protocol dependence")
    ) and line(ln, "NOT CHECKED"), ln
    assert dt < 30, dt
    print(
        "PASS correct entrypoint on a 64 x 64 map: exit 0, four PASS lines, under 30 s, no folder left behind"
    )

    st, ln = check(
        decay_case(
            tmp / "transposed", decay_fit(save="np.save(out / 't2.npy', t2.T)"), shape=(40, 40)
        ),
        tmp / "transposed",
    )
    assert st == 1 and "transpose" in line(ln, "FAIL orientation") and line(ln, "PASS bias"), ln
    st, ln = check(
        decay_case(tmp / "transposed2", decay_fit(save="np.save(out / 't2.npy', t2.T)")),
        tmp / "transposed2",
    )
    assert (
        st == 1
        and "axes are reordered" in line(ln, "FAIL orientation")
        and "transpose" in line(ln, "FAIL orientation")
    ), ln
    st, ln = check(
        decay_case(tmp / "flipped", decay_fit(save="np.save(out / 't2.npy', t2[:, ::-1])")),
        tmp / "flipped",
    )
    assert st == 1 and "flip of axis 1" in line(ln, "FAIL orientation"), ln
    print(
        "PASS transposed map (square and non-square grid) and flipped map: exit 1, FAIL orientation names the transpose / the flip"
    )

    st, ln = check(
        decay_case(tmp / "fixed", decay_fit(times="np.arange(1, 9) * 10.0")), tmp / "fixed"
    )
    assert (
        st == 1
        and "held fixed" in line(ln, "FAIL protocol dependence")
        and line(ln, "PASS bias")
        and line(ln, "PASS orientation")
    ), ln
    print(
        "PASS echo times held fixed in the script: exit 1, FAIL protocol dependence (plant A alone passes)"
    )

    st, ln = check(
        decay_case(tmp / "unit", decay_fit(save="np.save(out / 't2.npy', t2 / 1000)")), tmp / "unit"
    )
    assert (
        st == 1
        and "power of 1000" in line(ln, "FAIL factor")
        and "declared unit 'ms'" in line(ln, "FAIL factor")
    ), ln
    assert line(ln, "PASS bias") and line(ln, "PASS orientation"), ln
    st, ln = check(
        decay_case(
            tmp / "unit2",
            decay_fit(times=TE_READ + " / 1000", save="np.save(out / 't2.npy', t2 * 1e6)"),
        ),
        tmp / "unit2",
    )
    assert st == 1 and "power of 1000" in line(ln, "FAIL factor"), ln
    print(
        "PASS map in another unit than declared (1000 times smaller, 1000 times larger): exit 1, FAIL factor names the unit"
    )

    low = dict(t2=(14.0, 18.0, 24.0), sd=25.0, shape=(48, 56))
    st, ln = check(decay_case(tmp / "loglin", decay_fit(), **low), tmp / "loglin")
    assert (
        st == 1
        and "comes from the noise" in line(ln, "FAIL bias")
        and line(ln, "PASS factor")
        and not line(ln, "FAIL orientation")
    ), ln
    st, ln2 = check(decay_case(tmp / "floor", decay_fit(fit="floor"), **low), tmp / "floor")
    assert st == 0 and line(ln2, "PASS bias"), ln2
    print(
        "PASS low SNR: the log-linear fit of magnitude data exits 1 with FAIL bias (cause: noise); a fit that models the floor passes"
    )
    print("     " + line(ln, "FAIL bias")[:150])

    far = decay_case(
        tmp / "far",
        decay_fit(times=TE_READ.replace("te_list", "te_s")),
        t2=(4.0, 6.5, 9.0),
        te=np.arange(1, 9) * 0.7,
        unit="s",
        key="te_s",
    )
    st, ln = check(far, tmp / "far")
    assert st == 0 and " s. PLANTED" in ln[0] and "RECOVERY PASS" in ln[-1], ln
    print(
        "PASS values far from the usual range (T of 4 to 9 s): planted at the delivered values, exit 0"
    )

    # correct deliveries that a careless comparison fails
    # unbiased in the rate; T = 1 / rate < 0 where the rate is
    slow = decay_fit().replace("np.maximum(rate, 1e-12)", "rate")
    ws = tmp / "slow"
    decl = decay_case(ws, slow, t2=(300.0, 500.0, 800.0), sd=60.0, shape=(96, 120))
    negative = float(np.mean(np.load(ws / "t2.npy") < 0))
    st, ln = check(decl, ws)
    assert negative > 0.01 and st == 0 and line(ln, "PASS bias") and not line(ln, "FAIL"), (
        negative,
        ln,
    )
    own = (
        decay_fit(fit="floor")
        .replace(
            "float(json.loads((inp / 'protocol.json').read_text())['noise_sigma'])",
            "s[:6, :6].mean() / 1.2533",
        )
        .replace(
            "mask = s[..., 0] > 0.2 * s[..., 0].max()",
            "mask = s[..., 0] > 11.5 * s[:6, :6].mean() / 1.2533",
        )
    )
    # noise from a background corner; mask at 11.5 times it
    assert own.count("s[:6, :6].mean() / 1.2533") == 2
    st, ln = check(decay_case(tmp / "own", own, sd=40.0, shape=(48, 56)), tmp / "own")
    assert st == 0 and line(ln, "PASS bias") and not line(ln, "WARN coverage"), ln
    st, ln = check(
        decay_case(tmp / "own2", own, sd=40.0, shape=(48, 56), noise_sigma=80.0), tmp / "own2"
    )
    assert (
        st == 0 and line(ln, "WARN coverage") and line(ln, "WARN bias") and not line(ln, "FAIL")
    ), ln
    print(
        f"PASS no FAIL on a correct entrypoint: slow decay with {100 * negative:.0f} % negative times in the delivered map (median taken "
        "over 1 / T); an entrypoint that masks by its own noise estimate under a declared noise_sigma twice the real one leaves out "
        "more than half of a region of the planted copy (WARN coverage, WARN bias)"
    )


def test_other_models(tmp):
    truth, rng = phantom((28, 36), (0.7, 1.1, 1.6))
    ti = np.array([0.05, 0.2, 0.5, 1.0, 2.0, 4.0])
    clean = (
        800.0
        * (1 - 1.9 * np.exp(-ti / np.where(truth > 0, truth, 1.0)[..., None]))
        * (truth > 0)[..., None]
    )
    decl = {
        "model": "recovery",
        "estimate": "rate",
        "b_over_a": 1.9,
        "signal": {"file": "ir.npy", "key": None, "axis": 0, "kind": "magnitude"},
        "protocol": {"file": "ti_s.npy", "key": None, "unit": "s"},
        "result": {"file": "r1.npy", "key": None, "unit": "1/s", "delivered": "r1.npy"},
        "noise_sigma": 4.0,
        "tol_rel": 0.05,
    }
    files = {
        "ir.npy": np.moveaxis(magnitude(clean, 4.0, rng), -1, 0).astype(np.float32),
        "ti_s.npy": ti,
    }
    st, ln = check(
        deliver(tmp / "ir", RECOVERY_FIT.replace("KS", "range(len(ti))"), decl, files, "r1.npy"),
        tmp / "ir",
    )
    assert st == 0 and line(ln, "PASS protocol dependence") and "1/s" in ln[0], ln
    signed = dict(decl, signal=dict(decl["signal"], kind="signed"), noise_sigma=None)
    files = {"ir.npy": np.moveaxis(clean, -1, 0).astype(np.float32), "ti_s.npy": ti}
    st, ln = check(
        deliver(tmp / "ir_signed", RECOVERY_FIT.replace("KS", "[0]"), signed, files, "r1.npy"),
        tmp / "ir_signed",
    )
    assert st == 0 and "no noise" in ln[0], ln
    wrong = RECOVERY_FIT.replace("KS", "range(len(ti))").replace(
        "np.load(inp / 'ti_s.npy').astype(float)", "np.array([0.05, 0.2, 0.5, 1.0, 2.0, 4.0])"
    )
    files = {
        "ir.npy": np.moveaxis(magnitude(clean, 4.0, rng), -1, 0).astype(np.float32),
        "ti_s.npy": ti,
    }
    st, ln = check(deliver(tmp / "ir_wrong", wrong, decl, files, "r1.npy"), tmp / "ir_wrong")
    assert (
        st == 1 and "held fixed" in line(ln, "FAIL protocol dependence") and line(ln, "PASS bias")
    ), ln
    print(
        "PASS recovery (rate declared, time axis first): magnitude with noise and signed without noise exit 0; inversion times held fixed exit 1"
    )

    truth, rng = phantom((30, 26), (0.7e-3, 1.1e-3, 1.9e-3))
    bv = np.array([0, 0, 400, 400, 900, 900])
    clean = 3000.0 * np.exp(-bv * truth[..., None]) * (truth > 0)[..., None]
    decl = {
        "model": "adc",
        "signal": {"file": "dwi.npz", "key": "dwi", "axis": 0, "kind": "magnitude"},
        "protocol": {"file": "dwi.npz", "key": "bvals", "unit": "s/mm2"},
        "result": {"file": "maps.npz", "key": "adc", "unit": "um2/ms", "delivered": None},
        "noise_sigma": 30.0,
        "tol_rel": 0.08,
    }
    files = {
        "dwi.npz": {
            "dwi": np.rint(np.moveaxis(magnitude(clean, 30.0, rng), -1, 0)).astype(np.uint16),
            "bvals": bv,
        }
    }
    st, ln = check(deliver(tmp / "adc", adc_fit(), decl, files), tmp / "adc")
    assert (
        st == 0
        and "uint16" in ln[0]
        and "on the unchanged inputs" in ln[0]
        and line(ln, "PASS protocol dependence")
    ), ln
    st, ln = check(
        deliver(tmp / "adc_flip", adc_fit(save="d[::-1]"), decl, files), tmp / "adc_flip"
    )
    assert st == 1 and "flip of axis 0" in line(ln, "FAIL orientation"), ln
    st, ln = check(
        deliver(tmp / "adc_log10", adc_fit(log="np.log10"), decl, files), tmp / "adc_log10"
    )
    assert st == 1 and "scale" in line(ln, "FAIL factor") and "0.434" in line(ln, "FAIL factor"), ln
    st, ln = check(
        deliver(
            tmp / "adc_inline",
            adc_fit(),
            dict(decl, protocol={"values": bv.tolist(), "unit": "s/mm2"}),
            files,
        ),
        tmp / "adc_inline",
    )
    assert st == 0 and "declared inline" in line(ln, "NOT CHECKED protocol dependence"), ln
    print(
        "PASS adc (uint16 signal and b-values in one .npz, NaN background, result in um2/ms, delivered: null): exit 0; flipped map "
        "and log10 instead of ln exit 1 (orientation, scale 0.434); inline b-values: protocol dependence NOT CHECKED"
    )

    truth, rng = phantom((8, 20, 24), (60.0, 80.0, 110.0))
    te = np.arange(1, 7) * 16.0
    sig = 1000.0 * np.exp(-te / np.where(truth > 0, truth, 1.0)[..., None]) * (truth > 0)[..., None]
    files = {
        "echoes.npy": magnitude(sig, 5.0, rng).astype(np.float32),
        "protocol.json": {"te_list": te.tolist()},
    }
    decl = {
        "model": "decay",
        "estimate": "time",
        "signal": {"file": "echoes.npy", "key": None, "axis": 3, "kind": "magnitude"},
        "protocol": {"file": "protocol.json", "key": "te_list", "unit": "ms"},
        "result": {"file": "t2.npy", "key": None, "unit": "ms", "delivered": "t2.npy"},
        "noise_sigma": 5.0,
        "tol_rel": 0.05,
    }
    st, ln = check(deliver(tmp / "vol", decay_fit(), decl, files, "t2.npy"), tmp / "vol")
    assert st == 0 and "PLANTED 4 regions" in ln[0], ln
    st, ln = check(
        deliver(
            tmp / "vol_swap",
            decay_fit(save="np.save(out / 't2.npy', t2[::-1].transpose(0, 2, 1))"),
            decl,
            files,
            "t2.npy",
        ),
        tmp / "vol_swap",
    )
    assert st == 1 and line(ln, "FAIL orientation"), ln
    print(
        "PASS 3-D volume: four regions, exit 0; slices reversed and in-plane axes swapped: exit 1, FAIL orientation"
    )


def test_not_compared(tmp):
    """A usable declaration with nothing to compare: no PASS or FAIL line, a last line NOT CHECKED, status 0 (strict: 2)."""

    def quiet(ln):
        said = any(l.startswith(("PASS", "FAIL", "RECOVERY")) for l in ln)
        return not said and ln[-1].startswith("NOT CHECKED")

    ws = tmp / "cropped"
    decl = decay_case(ws, decay_fit(save="np.save(out / 't2.npy', t2[4:-4, 4:-4])"))
    st, ln = check(decl, ws)
    assert (
        st == 0
        and quiet(ln)
        and "another grid" in ln[-1]
        and "(24, 32)" in line(ln, "NOT CHECKED recovery:")
    ), ln
    strict = rc.run_check(decl, root=ws, strict=True)
    assert strict == (2, ln), strict
    (ws / "recover.json").write_text(json.dumps(decl))
    env = dict(os.environ, TMPDIR=tempfile.gettempdir())
    me = [sys.executable, "-I", "-B", os.path.join(HERE, "recover_check.py"), "recover.json"]
    r = subprocess.run(me, capture_output=True, text=True, env=env, cwd=ws)
    assert r.returncode == 0 and r.stdout.strip().splitlines() == ln, r.stdout + r.stderr
    assert (
        subprocess.run(
            me + ["--strict"], capture_output=True, text=True, env=env, cwd=ws
        ).returncode
        == 2
    )
    print(
        "PASS correct entrypoint that delivers a cropped map: NOT CHECKED recovery, no PASS and no FAIL line, exit 0; --strict exits 2"
    )

    ws = tmp / "stops"
    # the delivered map is made; now the entrypoint guards its input
    decl = decay_case(ws, decay_fit())
    total = float(np.load(ws / "inputs" / "echoes.npy").astype(float).sum())
    guard = f"if abs(s.sum() - {total!r}) > 1e-6 * {total!r}: raise SystemExit('this is not the signal of the study')\nte = "
    (ws / "fit.py").write_text(decay_fit().replace("\nte = ", "\n" + guard, 1))
    st, ln = check(decl, ws)
    assert (
        st == 0
        and quiet(ln)
        and "this is not the signal of the study" in line(ln, "NOT CHECKED recovery:")
    ), ln
    st, ln = check(decay_case(tmp / "one", decay_fit(), shape=(2,)), tmp / "one")
    assert st == 0 and quiet(ln) and "too few voxels" in ln[-1], ln
    print(
        "PASS entrypoint that stops on the planted copy (its last error line is repeated) and a signal of one voxel: NOT CHECKED, exit 0"
    )


def test_declarations(tmp):
    ws = tmp / "decl"
    good = decay_case(ws, decay_fit())
    bad = {
        "no tol_rel": dict(good, tol_rel=None),
        "another model": dict(good, model="vfa"),
        "a key that is not known": dict(good, snr=30),
        "a template text left in": dict(good, inputs="<the real input folder>"),
        "no signal file": dict(good, signal=dict(good["signal"], file="none.npy")),
        "a unit that is not known": dict(good, result=dict(good["result"], unit="msec")),
        "a wrong axis": dict(good, signal=dict(good["signal"], axis=0)),
        "no entrypoint script": dict(good, entrypoint="python other.py {inputs} {out}"),
        "no noise_sigma": {k: v for k, v in good.items() if k != "noise_sigma"},
    }
    for what, decl in bad.items():
        st, printed = command_line(decl, ws)
        assert st == 2 and printed.startswith("DECLARATION NOT USABLE"), (what, st, printed)
        assert not os.listdir(tempfile.gettempdir())
        assert what != "another model" or all(m in printed for m in rc.MODELS), printed
    print(
        f"PASS {len(bad)} declarations that cannot be used exit 2 with the reason; another model lists the models that exist"
    )

    env = dict(os.environ, TMPDIR=tempfile.gettempdir())
    me = [sys.executable, "-I", "-B", os.path.join(HERE, "recover_check.py")]
    for model in rc.MODELS:
        r = subprocess.run(me + ["--template", model], capture_output=True, text=True, env=env)
        decl = json.loads(r.stdout)
        (ws / "t.json").write_text(r.stdout)
        assert r.returncode == 0 and decl["model"] == model and decl["tol_rel"].startswith("<"), (
            r.stdout
        )
        r = subprocess.run(me + ["t.json"], capture_output=True, text=True, env=env, cwd=ws)
        assert r.returncode == 2 and "fill in" in r.stdout, r.stdout
    (ws / "recover.json").write_text(json.dumps(good))
    r = subprocess.run(me + ["recover.json"], capture_output=True, text=True, env=env, cwd=ws)
    assert r.returncode == 0 and r.stdout.strip().splitlines()[-1].startswith("RECOVERY PASS"), (
        r.stdout + r.stderr
    )
    api = subprocess.run(me + ["--api"], capture_output=True, text=True)
    assert (
        api.returncode == 0
        and "run_check(" in api.stdout
        and "signal_decay(" in api.stdout
        and len(api.stdout) < 10000
    )
    one = subprocess.run(
        me + ["--api", "run_check", "template", "signal_recovery", "planted_regions", "main"],
        capture_output=True,
        text=True,
    )
    assert one.returncode == 0 and "not described" not in one.stdout, one.stdout
    assert subprocess.run(me + ["--help"], capture_output=True, text=True).returncode == 0
    assert not os.listdir(tempfile.gettempdir())
    print(
        "PASS command line: --template of every model is JSON that exits 2 until it is filled in; a filled declaration exits 0; --api, --help"
    )


def test_delivered_file(tmp):
    """result.delivered that gives no numbers: exit 2 and one line, which starts with the reason for that file."""
    ws = tmp / "delivered"
    good = decay_case(ws, decay_fit())
    np.savez(ws / "maps.npz", r2=np.ones((2, 2)))
    (ws / "maps.json").write_text(json.dumps({"r2": [[60.0, 80.0]]}))
    (ws / "broken.npy").write_bytes(b"no array")
    (ws / "t2.txt").write_text("60 80")
    (ws / "words.json").write_text(json.dumps(["long", "short"]))
    reasons = {  # (delivered file, declared key): the reason, up to the words of numpy for broken.npy
        ("none.npy", None): f"no file {ws.resolve() / 'none.npy'}",
        ("maps.npz", "t2"): "maps.npz holds the arrays ['r2']; declare one of them as \"key\"",
        ("maps.json", "t2"): "maps.json: no key 't2'; the keys are ['r2']",
        ("broken.npy", None): "cannot read broken.npy (",
        ("t2.txt", None): "t2.txt: the formats are .npy, .npz, .json and NIfTI",
        ("words.json", None): "the entry is not an array of numbers",
    }
    wrong = {}
    for (name, key), reason in reasons.items():
        st, printed = command_line(
            dict(good, result=dict(good["result"], delivered=name, key=key)), ws
        )
        start = f"DECLARATION NOT USABLE: result.delivered: {reason}"
        if st != 2 or not printed.startswith(start) or printed.count("\n") != 1:
            wrong[name] = (st, printed)
    assert not wrong, wrong
    assert not os.listdir(tempfile.gettempdir())
    print(
        f"PASS result.delivered: {len(reasons)} files that give no numbers exit 2, each with its reason; a file of words is not an array of numbers"
    )


def main():
    tmp = Path(tempfile.mkdtemp(prefix="test_recover_check_"))
    old = tempfile.tempdir
    (tmp / "tmp").mkdir()
    tempfile.tempdir = str(tmp / "tmp")  # every run folder of the check must be gone from here
    try:
        test_forward_models()
        test_regions()
        test_decay(tmp)
        test_other_models(tmp)
        test_not_compared(tmp)
        test_declarations(tmp)
        test_delivered_file(tmp)
    finally:
        tempfile.tempdir = old
        shutil.rmtree(tmp, ignore_errors=True)
    print("all recover_check tests passed")


if __name__ == "__main__":
    main()
