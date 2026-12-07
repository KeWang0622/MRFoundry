"""Tests of mrfoundry_seqlib, setup_koma_julia.sh and example_pipeline.py: python test_seqlib.py (no arguments).
Needs pypulseq and numpy; KomaMRI is replaced by a stub (an ideal-signal stand-in for komamripy and a stub Julia
executable); with komamripy installed the last test also runs the real simulator.

Truth comes from code that shares nothing with the library: the exported-sequence checker (measure) and pypulseq's
calculate_kspace on the read-back file, a Bloch rotation loop for the slice profile, a recursion for the approach to
steady state, pp.make_trapezoid for the shortest trapezoid, closed forms for units. The builders are imported from
the library; this file holds tests only. Every file is written to a temporary folder that is removed."""

import contextlib
import importlib.util
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import types
import warnings

import numpy as np
import pypulseq as pp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mrfoundry_seqlib as L  # noqa: E402
import check_exported_seq as C  # noqa: E402


def _raises(fn, *needles):
    """Call fn(); it must raise ValueError whose text holds every needle. Returns the message."""
    try:
        fn()
    except ValueError as e:
        assert all(n in str(e) for n in needles), (needles, str(e))
        return str(e)
    raise AssertionError(f"no ValueError; expected one naming {needles}")


def _run(cmd, cwd=None, **kw):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, **kw)


def _main(module_main, argv):
    """Run a command-line main() in this process: returns (exit status, printed text)."""
    old, buf, code = sys.argv, io.StringIO(), 0
    sys.argv = list(argv)
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            code = module_main()
    except SystemExit as e:
        code = e.code
    finally:
        sys.argv = old
    return (code or 0), buf.getvalue()


def _kspace(path):
    """(k (n_adc, n_samples, 3) in cycles/m, t (n_adc, n_samples) in s) of a read-back file, from pypulseq."""
    s = pp.Sequence()
    s.read(str(path))
    k, t = C._kspace(s)
    ns = [s.get_block(i).adc.num_samples for i in s.block_events if s.get_block(i).adc is not None]
    return k.reshape(len(ns), ns[0], 3), t.reshape(len(ns), ns[0])


def _ideal_signal(path, x, y, z, rho):
    """sum(rho exp(-2 pi i k.r)) at every ADC sample of a read-back file, in file order."""
    k = _kspace(path)[0].reshape(-1, 3)
    cycles = np.outer(k[:, 0], x) + np.outer(k[:, 1], y) + np.outer(k[:, 2], z)
    return np.exp(-2j * np.pi * cycles) @ rho


def _disc_object(n, step_m, discs):
    """Spins on an n x n grid with step_m between neighbours and index n // 2 at r = 0: (x, y, rho), each [y, x].
    discs: (centre index x, centre index y, radius squared in steps, density) of every disc; rho is their sum."""
    yy, xx = np.mgrid[0:n, 0:n]
    rho = sum(((xx - cx) ** 2 + (yy - cy) ** 2 <= r2) * density for cx, cy, r2, density in discs)
    return (xx - n // 2) * step_m, (yy - n // 2) * step_m, rho


def _echo_times(t, k0_even, k0_odd):
    """Echo times read back from the exported file: for every line, the time of the ADC sample that the builder places
    at k = 0 (sample k0_even on even lines, k0_odd on odd lines). t: (lines, samples) sample times in s."""
    return np.array([row[k0_even if j % 2 == 0 else k0_odd] for j, row in enumerate(t)])


def _bloch_fwhm(rf, gz, flip_scale=1.0):
    """Slice FWHM (m) from a Bloch simulation by rotations: RF sample = rotation about x, gradient = precession about z."""
    t = np.asarray(rf.t, float)
    b1 = np.real(np.asarray(rf.signal)) * flip_scale
    dt = np.diff(np.r_[0.0, (t[:-1] + t[1:]) / 2, float(rf.shape_dur)])
    z = np.linspace(-1.5, 1.5, 1201) * 4.0 / (abs(gz.amplitude) * float(rf.shape_dur))
    mx = np.zeros_like(z)
    my = np.zeros_like(z)
    mz = np.ones_like(z)
    for b, d in zip(b1, dt):
        a = 2 * np.pi * b * d
        my, mz = my * np.cos(a) + mz * np.sin(a), -my * np.sin(a) + mz * np.cos(a)
        p = 2 * np.pi * gz.amplitude * z * d
        mx, my = mx * np.cos(p) + my * np.sin(p), -mx * np.sin(p) + my * np.cos(p)
    m = np.hypot(mx, my)
    h = m[len(z) // 2] / 2
    i = np.nonzero(m >= h)[0]
    lo, hi = i[0], i[-1]
    left = z[lo - 1] + (z[lo] - z[lo - 1]) * (h - m[lo - 1]) / (m[lo] - m[lo - 1])
    right = z[hi] + (z[hi + 1] - z[hi]) * (m[hi] - h) / (m[hi] - m[hi + 1])
    return right - left


def _fake_komamripy():
    """Stand-in for komamripy with the ideal signal sum(rho exp(-2 pi i k.r)) of the file it is given."""
    km = types.ModuleType("komamripy")
    km.Phantom = lambda **kw: kw
    km.HardwareLimits = lambda **kw: kw
    km.Scanner = lambda **kw: kw
    km.files = types.SimpleNamespace(read_seq=lambda p: p)

    def simulate(obj, seq, scanner, sim_params=None):
        return _ideal_signal(seq, obj["x"], obj["y"], obj["z"], obj["ρ"])[:, None]

    km.simulate = simulate
    return km


# two argument sets per family: one on the block raster, one with timings off it
ARGUMENT_SETS = {
    "cartesian_gre": [
        dict(
            nx=16,
            ny=8,
            fov_m=0.30,
            te_s=5e-3,
            tr_s=12e-3,
            flip_deg=10,
            slice_thickness_m=7e-3,
            dwell_s=50e-6,
            dummies=2,
        ),
        dict(
            nx=12,
            fov_m=0.16,
            te_s=4.2073e-3,
            tr_s=9.5e-3,
            flip_deg=20,
            slice_thickness_m=8e-3,
            dwell_s=25e-6,
            dummies=3,
            rf_spoil_deg=50,
            spoil_cycles=3,
        ),
    ],
    "radial_gre": [
        dict(
            nx=16,
            spokes=8,
            fov_m=0.30,
            te_s=3.9e-3,
            tr_s=10e-3,
            flip_deg=8,
            slice_thickness_m=7e-3,
            dwell_s=25e-6,
        ),
        dict(
            nx=12,
            spokes=6,
            fov_m=0.16,
            te_s=3.8331e-3,
            tr_s=8.25e-3,
            flip_deg=15,
            slice_thickness_m=8e-3,
            dwell_s=12e-6,
            dummies=2,
        ),
    ],
    "ir_gre": [
        dict(nx=8, ti_s=(0.1, 0.22), te_s=4e-3, period_s=0.5),
        dict(
            nx=8,
            ny=4,
            ti_s=0.0751234,
            te_s=4.5005e-3,
            period_s=0.25,
            flip_deg=15,
            slice_thickness_m=6e-3,
        ),
    ],
    "bssfp": [
        dict(nx=16, ny=8, tr_s=6e-3, flip_deg=30, dummies=4),
        dict(nx=12, fov_m=0.16, tr_s=5.39e-3, flip_deg=50, slice_thickness_m=7e-3, dummies=3),
    ],
    "spin_echo": [
        dict(nx=8, te_s=20e-3, tr_s=0.1),
        dict(nx=8, ny=4, te_s=24.0073e-3, tr_s=0.08, slice_thickness_m=4e-3, crusher_cycles=3),
    ],
    "cpmg": [
        dict(n_echo=4, echo_interval_s=16e-3, crusher_area_per_m=550.0),
        dict(
            n_echo=6,
            echo_interval_s=18.004e-3,
            crusher_area_per_m=650.0,
            n_samples=12,
            dwell_s=25e-6,
        ),
    ],
    "epi": [
        dict(nx=30, ny=12, fov_m=0.30, dwell_s=6e-6, te_s=0.015),
        dict(
            nx=16,
            ny=10,
            fov_m=0.16,
            dwell_s=8e-6,
            te_s=0.0123456,
            echo_interval_s=0.7e-3,
            oversample=2,
            extra=1,
            flip_deg=60,
            slice_thickness_m=7e-3,
        ),
    ],
    "gre_line": [
        dict(nx=10, fov_m=0.30, dwell_s=50e-6, te_s=4e-3),
        dict(nx=12, ny=6, fov_m=0.16, dwell_s=12e-6, te_s=4.5013e-3, oversample=2, extra=1),
    ],
}


def test_import_is_silent_and_api_lists_everything():
    o = _run(
        [
            sys.executable,
            "-I",
            "-B",
            "-c",
            f"import sys, time; sys.path.insert(0, {HERE!r}); t = time.time(); import mrfoundry_seqlib as L; "
            "print(len(L.FAMILIES), round(time.time() - t, 2))",
        ]
    )
    assert (
        o.returncode == 0
        and o.stderr == ""
        and len(o.stdout.split()) == 2
        and o.stdout.split()[0] == "8"
    ), (o.stdout, o.stderr[-300:])
    api = _run(
        [sys.executable, "-I", "-B", os.path.join(HERE, "mrfoundry_seqlib.py"), "--api"]
    ).stdout
    names = list(L.FAMILIES) + [
        "fill_block",
        "reach_interval",
        "split_interval",
        "Timeline",
        "hard_pulse",
        "refocusing_blocks",
        "radial_spoke",
        "phase_encoding",
        "line_loop",
        "dummy_count",
        "shortest_trapezoid",
        "shortest_readout",
        "mT_m_to_Hz_m",
        "export",
        "slice_fwhm",
        "through_slice",
    ]
    missing = [n for n in names if f"\n{n}(" not in api]
    assert not missing and len(api) <= 10000, (missing, len(api))
    public = [
        l.split("(")[0]
        for l in api.splitlines()
        if l and not l.startswith(" ") and "(" in l and l.split("(")[0].isidentifier()
    ]
    full = _run(
        [sys.executable, "-I", "-B", os.path.join(HERE, "mrfoundry_seqlib.py"), "--api"] + public
    ).stdout
    assert "[not described" not in full, [l for l in full.splitlines() if "not described" in l]
    print(
        f"import prints nothing and runs no test ({o.stdout.split()[1]} s); --api names the 8 builders, the parts and the timing helpers "
        f"in {len(api)} characters; every argument of {len(public)} public functions is described"
    )


def test_one_command_builds_a_checked_file():
    with tempfile.TemporaryDirectory() as d:
        seqlib = os.path.join(HERE, "mrfoundry_seqlib.py")
        out = os.path.join(d, "gre.seq")
        o = _run(
            [
                sys.executable,
                "-I",
                "-B",
                seqlib,
                "build",
                "cartesian_gre",
                "--out",
                out,
                "nx=12",
                "ny=6",
                "te_s=0.0045",
                "tr_s=0.011",
                "dummies=2",
                "max_grad_mT_m=50",
                "max_slew_T_m_s=200",
            ]
        )
        assert (
            o.returncode == 0
            and os.path.exists(out)
            and os.path.exists(os.path.join(d, "gre.spec.json"))
        ), (o.returncode, o.stdout[-400:], o.stderr[-400:])
        assert (
            "te_s = 0.0045" in o.stdout and "tr_s = 0.011" in o.stdout and "--spec" in o.stdout
        ), o.stdout
        spec = json.load(open(os.path.join(d, "gre.spec.json")))
        assert (
            spec["te"] == [0.0045]
            and spec["tr"] == [0.011]
            and spec["matrix"] == [12, 6]
            and spec["max_grad"] == 50
            and spec["max_slew"] == 200
        ), spec
        c = _run(
            [
                sys.executable,
                "-I",
                "-B",
                os.path.join(HERE, "check_exported_seq.py"),
                out,
                "--spec",
                os.path.join(d, "gre.spec.json"),
                "--strict",
            ]
        )
        assert c.returncode == 0 and "VERDICT: PASS" in c.stdout and "\nFAIL" not in c.stdout, (
            c.returncode,
            c.stdout[-600:],
            c.stderr[-300:],
        )
        lst = _run([sys.executable, "-I", "-B", seqlib, "build", "--list"]).stdout
        assert (
            all(f"{f}: " in lst for f in L.FAMILIES) and "te_s=" in lst and "max_grad_mT_m=" in lst
        ), lst
        bad = _run(
            [
                sys.executable,
                "-I",
                "-B",
                seqlib,
                "build",
                "cartesian_gre",
                "--out",
                os.path.join(d, "x.seq"),
                "te=0.005",
            ]
        )
        assert (
            bad.returncode == 2
            and "te_s" in bad.stdout
            and not os.path.exists(os.path.join(d, "x.seq"))
        ), (bad.returncode, bad.stdout)
        short = _run(
            [
                sys.executable,
                "-I",
                "-B",
                seqlib,
                "build",
                "cartesian_gre",
                "--out",
                os.path.join(d, "x.seq"),
                "te_s=0.001",
            ]
        )
        assert (
            short.returncode == 1
            and "short by" in short.stdout
            and not os.path.exists(os.path.join(d, "x.seq"))
        ), (short.returncode, short.stdout)
        # cpmg has two protocol values without a default: --list marks them, the command names the missing ones, Python raises TypeError
        cs = os.path.join(d, "c.seq")
        cmd = [sys.executable, "-I", "-B", seqlib, "build", "cpmg", "--out", cs]
        assert (
            "echo_interval_s=REQUIRED crusher_area_per_m=REQUIRED n_echo=8" in lst
            and lst.count("=REQUIRED") == 2
        ), lst
        none = _run(cmd)
        one = _run(cmd + ["echo_interval_s=0.016"])
        assert (
            none.returncode == 2
            and "echo_interval_s=VALUE crusher_area_per_m=VALUE" in none.stdout
            and "missing: echo_interval_s crusher_area_per_m" in none.stdout
        ), none.stdout
        assert (
            one.returncode == 2
            and one.stdout.count("missing: crusher_area_per_m") == 1
            and not os.path.exists(cs)
        ), (one.returncode, one.stdout)
        both = _run(cmd + ["echo_interval_s=0.016", "crusher_area_per_m=550", "n_echo=3"])
        assert (
            both.returncode == 0 and os.path.exists(cs) and "echo_interval_s = 0.016" in both.stdout
        ), (both.returncode, both.stdout[-300:])
        # the checker's key keeps its name
        assert json.load(open(os.path.join(d, "c.spec.json")))["echo_spacing"] == 0.016
    for kw in ({}, dict(echo_interval_s=16e-3), dict(crusher_area_per_m=550.0)):
        try:
            L.cpmg(**kw)
            raise AssertionError(f"cpmg({kw}) built without a required argument")
        except TypeError as e:
            assert all(
                (n in str(e)) != (n in kw) for n in ("echo_interval_s", "crusher_area_per_m")
            ), (kw, str(e))


def test_every_builder_passes_the_checker_with_its_own_spec():
    with tempfile.TemporaryDirectory() as d:
        for fam, sets in ARGUMENT_SETS.items():
            for n, kw in enumerate(sets):
                seq, info = getattr(L, fam)(**kw)
                path, spec_path = L.export(seq, info, os.path.join(d, f"{fam}_{n}.seq"))
                spec = json.load(open(spec_path))
                assert spec == json.loads(json.dumps(info["spec"])), fam
                rep, checks = C.measure(path, **spec)
                bad = [(c["item"], c["detail"]) for c in checks if not c["pass"]]
                warn = [c["item"] for c in checks if c.get("warn")] + rep.get("margin_warnings", [])
                assert not bad and not warn and not rep["not_checked"], (
                    fam,
                    kw,
                    bad,
                    warn,
                    rep["not_checked"],
                )
                want = {"te_ms": kw.get("te_s"), "tr_ms": kw.get("tr_s"), "ti_ms": kw.get("ti_s")}
                if fam == "bssfp":
                    want["te_ms"] = kw["tr_s"] / 2
                if fam == "cpmg":
                    want["te_ms"] = [kw["echo_interval_s"] * (i + 1) for i in range(kw["n_echo"])]
                if fam in ("cpmg", "epi") and kw.get("echo_interval_s"):
                    want["echo_spacing_ms"] = kw["echo_interval_s"]
                # the checker's measurement of the export against the REQUEST, 1 us
                for key, w in want.items():
                    if w is None:
                        continue
                    got = np.sort(np.atleast_1d(rep[key])) * 1e-3
                    w = np.sort(np.atleast_1d(w))
                    assert got.shape == w.shape and np.max(abs(got - w)) <= 1e-6 + 1e-9, (
                        fam,
                        key,
                        got,
                        w,
                    )
                    real = info[
                        {
                            "te_ms": "te_s",
                            "tr_ms": "tr_s",
                            "ti_ms": "ti_s",
                            "echo_spacing_ms": "echo_interval_s",
                        }[key]
                    ]
                    # info = what the file does
                    assert np.max(abs(np.sort(np.atleast_1d(real)) - got)) <= 0.06e-6, (
                        fam,
                        key,
                        real,
                        got,
                    )
                if "slice_fwhm_m" in info:
                    thk = kw.get("slice_thickness_m", 5e-3)
                    assert (
                        abs(rep["excitation_slice_fwhm_mm"][0] * 1e-3 - thk) <= 0.02 * thk
                        and abs(info["slice_fwhm_m"] - thk) <= 0.005 * thk
                    ), (fam, rep["excitation_slice_fwhm_mm"])
                code, text = _main(
                    C.main, ["check_exported_seq.py", path, "--spec", spec_path, "--strict"]
                )
                assert code == 0 and "VERDICT: PASS" in text, (fam, kw, code, text[-500:])
        print(
            f"{len(ARGUMENT_SETS)} builders x 2 argument sets: every exported file passes the checker with its own spec (no FAIL, no WARN, nothing "
            "NOT CHECKED, --strict exit 0); TE, TR, TI and echo spacing measured from the export are within 1 us of the request; slice FWHM within 2 %"
        )


def test_edge_cases_of_the_builders():
    with tempfile.TemporaryDirectory() as d:
        # EPI: every sub-raster remainder of TE, 0 to 9 us (the RF shift changes the rephaser)
        got = []
        for i in range(10):
            te = 0.013780 + i * 1e-6
            seq, info = L.epi(
                nx=16, ny=4, fov_m=0.30, dwell_s=10e-6, te_s=te, oversample=2, extra=2
            )
            got.append(abs(info["te_s"] - te))
            if i in (4, 9):
                p, sp = L.export(seq, info, os.path.join(d, "e.seq"))
                rep, checks = C.measure(p, **json.load(open(sp)))
                assert abs(rep["te_ms"][0] * 1e-3 - te) <= 1e-6 + 1e-9 and all(
                    c["pass"] for c in checks
                ), (te, rep["te_ms"])
        assert max(got) <= 1e-6 + 1e-12, got
        small = [
            ("cartesian_gre", dict(nx=8, ny=1, dummies=0)),
            ("cartesian_gre", dict(nx=8, ny=2, dummies=0)),
            ("radial_gre", dict(nx=8, spokes=2)),
            ("ir_gre", dict(nx=8, ny=1, ti_s=0.1, period_s=0.3)),
            ("bssfp", dict(nx=8, ny=2, dummies=0)),
            ("spin_echo", dict(nx=8, ny=1)),
            ("cpmg", dict(n_echo=1, echo_interval_s=16e-3, crusher_area_per_m=550.0)),
            ("epi", dict(nx=8, ny=1)),
            ("gre_line", dict(nx=9, ny=1)),
        ]
        # one excitation has no TR, one echo no spacing, two excitations no quadratic phase
        for fam, kw in small:
            seq, info = getattr(L, fam)(**kw)
            p, sp = L.export(seq, info, os.path.join(d, "s.seq"))
            spec = json.load(open(sp))
            rep, checks = C.measure(p, **spec)
            bad = [c["item"] for c in checks if not c["pass"] or c.get("warn")]
            assert not bad and not rep["not_checked"], (fam, kw, bad, rep["not_checked"])
    _raises(lambda: L.bssfp(nx=8, ny=1, dummies=0), "at least 2")
    _raises(lambda: L.radial_gre(nx=8, spokes=1), "at least 2")
    # a fixed-duration gradient that cannot hold its area names the argument and the shortest duration
    _raises(
        lambda: L.spin_echo(nx=8, ny=2, slice_thickness_m=3e-3, crusher_cycles=4.0),
        "crusher_s = 1 ms",
        "at least 1290 us",
        "short by 290.0 us",
    )
    _raises(
        lambda: L.cartesian_gre(nx=8, ny=2, spoil_cycles=10.0), "spoiler_s = 1.5 ms", "short by"
    )
    _raises(
        lambda: L.cartesian_gre(nx=8, ny=2, slice_thickness_m=2e-3),
        "prephaser_s = 1 ms",
        "short by 100.0 us",
    )
    _raises(lambda: L.refocusing_blocks(L.make_system(), 3000.0, 1e-3), "crusher_s", "short by")
    seq, info = L.spin_echo(
        nx=8, ny=2, slice_thickness_m=3e-3, crusher_cycles=4.0, crusher_s=1.29e-3
    )
    assert info["te_s"] == 0.03
    # a dwell that needs more than the amplitude limit names dwell_s and the shortest dwell, 1 / (fov x limit in Hz/m)
    gam = 42.576e6
    lim50 = L.make_system(max_grad_mT_m=50.0)
    # the builders design at 95 % of the limit
    _raises(
        lambda: L.epi(nx=16, ny=4, fov_m=0.08, dwell_s=6e-6, te_s=0.02, system=lim50),
        "dwell_s = 6 us",
        "fov_m = 0.08 m",
        f"shortest dwell {1e6 / (0.08 * 0.95 * 50e-3 * gam):.2f} us",
    )
    _raises(
        lambda: L.centered_readout(L.make_system(), 16, 0.1, 6e-6),
        "dwell_s = 6 us",
        f"shortest dwell {1e6 / (0.1 * 32e-3 * gam):.2f} us",
    )
    assert (
        abs(L.centered_readout(L.make_system(), 16, 0.1, 8e-6)[0].amplitude * 0.1 * 8e-6 - 1) < 1e-9
    )
    print(
        f"edge cases: EPI meets TE for all 10 sub-raster remainders (worst {max(got) * 1e6:.2f} us); {len(small)} smallest files (one excitation, one "
        "echo, two excitations) pass the checker with their spec; one-excitation bSSFP and one-spoke radial are refused; a crusher, spoiler or "
        "prephaser too short for its area raises with the argument name and the shortest duration, which then builds; a dwell above the "
        "amplitude limit raises with dwell_s and the shortest dwell"
    )


def test_unreachable_timings_raise_with_the_shortfall():
    g = dict(nx=12, ny=4, dummies=1)
    _raises(
        lambda: L.cartesian_gre(te_s=2.3e-3, **g), "TE", "at least 2.3700 ms", "short by 70.0 us"
    )
    seq, info = L.cartesian_gre(te_s=2.37e-3, **g)
    assert info["te_s"] == 2.37e-3  # the named shortest TE builds
    # A block lasts as long as its longest event: the 1.5 ms rewinder + spoiler block does not fit in the 0.65 ms left
    _raises(
        lambda: L.cartesian_gre(te_s=4e-3, tr_s=6e-3, **g),
        "TR",
        "shortest feasible 6.8500 ms",
        "short by 850.0 us",
    )
    with tempfile.TemporaryDirectory() as d:
        seq, info = L.cartesian_gre(te_s=4e-3, tr_s=6.85e-3, **g)
        p, _ = L.export(seq, info, os.path.join(d, "a.seq"))
        rep, _ = C.measure(p)
        assert np.allclose(rep["tr_ms"], [6.85], atol=1e-6) and np.allclose(
            rep["te_ms"], [4.0], atol=1e-6
        ), (rep["te_ms"], rep["tr_ms"])
    _raises(
        lambda: L.cartesian_gre(tr_s=20.003e-3, **g),
        "TR",
        "3 us above the 10 us block raster",
        "20.000",
        "20.010",
    )
    _raises(lambda: L.radial_gre(nx=12, spokes=4, te_s=1e-3), "TE", "short by")
    _raises(lambda: L.ir_gre(nx=8, ny=2, ti_s=1e-3), "TI", "short by")
    _raises(lambda: L.ir_gre(nx=8, ny=2, ti_s=0.4, period_s=0.3), "inversion period", "short by")
    _raises(lambda: L.bssfp(nx=12, ny=4, tr_s=2e-3), "TE = TR/2", "short by")
    _raises(lambda: L.spin_echo(nx=8, ny=2, te_s=6e-3), "TE/2", "short by")
    _raises(lambda: L.cpmg(3e-3, 550.0, n_echo=2), "echo spacing", "short by")
    _raises(
        lambda: L.cpmg(n_echo=2, echo_interval_s=16.001e-3, crusher_area_per_m=550.0),
        "echo spacing",
        "16.000 ms",
        "16.002 ms",
        "1.0 us",
    )
    _raises(lambda: L.epi(nx=16, te_s=3e-3), "TE", "short by")
    _raises(lambda: L.epi(nx=16, echo_interval_s=0.2e-3), "echo spacing", "short by")
    _raises(lambda: L.epi(nx=16, echo_interval_s=0.503e-3), "echo spacing", "gradient raster")
    _raises(lambda: L.gre_line(nx=10, te_s=1e-3), "TE", "short by")


def test_fill_block():
    s = L.make_system()
    sp = pp.make_trapezoid("z", area=600.0, duration=1.2e-3, system=s)
    ev = L.fill_block(9e-3, 6.5e-3, sp)
    assert ev[0] is sp and abs(pp.calc_duration(*ev) - 2.5e-3) < 1e-12, ev
    assert (
        L.fill_block(9e-3, 9e-3) == []
        and abs(pp.calc_duration(*L.fill_block(9e-3, 7.8e-3, sp)) - 1.2e-3) < 1e-12
    )
    _raises(
        lambda: L.fill_block(9e-3, 8.2e-3, sp, what="TR"),
        "TR",
        "shortest feasible 9.400 ms",
        "short by 400.0 us",
    )
    # the delay alone knows nothing of the spoiler: 8.2 + 1.2 ms = 9.4 ms, not 9 ms
    assert abs(L.fill_delay(9e-3, 8.2e-3) - 0.8e-3) < 1e-12
    assert "longest event" in L.fill_block.__doc__.splitlines()[0]


def test_split_interval_and_reach_interval():
    s = L.make_system()
    r = s.block_duration_raster
    worst = [0.0, 0.0]
    bad = []
    for i in range(0, 101):
        w = i * 0.25e-6
        d, sh = L.split_interval(2e-3 + w, 2e-3, s)
        got = d + ((r - sh) if sh else 0.0)
        worst[0] = max(worst[0], abs(got - w))
        if abs(got - w) > 0.5e-6 + 1e-12:
            bad.append(round(w * 1e6, 2))
    assert not bad, (
        f"split_interval misses the interval by up to {worst[0] * 1e6:.2f} us for remainders (us) {bad}"
    )
    for i in range(0, 101):
        w = i * 0.25e-6
        d, sh = L.reach_interval(2e-3 + w, 2e-3, s)
        assert (
            abs(d / r - round(d / r)) < 1e-9
            and -1e-12 <= sh < r
            and abs(sh * 1e6 - round(sh * 1e6)) < 1e-6
        ), (w, d, sh)
        worst[1] = max(worst[1], abs(d + sh - w))
    assert worst[1] <= 0.5e-6 + 1e-12, worst
    _raises(lambda: L.reach_interval(1.9e-3, 2e-3, s, what="TI"), "TI", "short by 100.0 us")
    _raises(lambda: L.split_interval(1.9e-3, 2e-3, s), "short by 100.0 us")
    print(
        f"split_interval and reach_interval: remainders 0 to 25 us in 0.25 us steps are met within {worst[0] * 1e6:.2f} / {worst[1] * 1e6:.2f} us; "
        "a target below the blocks raises with the shortfall"
    )


def test_epi_echo_intervals_are_equal():
    s = L.make_system()
    res = []
    worst = 0.0
    with tempfile.TemporaryDirectory() as d:
        # matrix, lines, FOV (m), dwell (s), oversample, extra; in the last case samples x dwell = 192 us is off the gradient raster (padded flat top)
        for nx, ny, fov, dwell, os_, extra in (
            (30, 10, 0.30, 6e-6, 1, 0),
            (48, 8, 0.32, 8e-6, 1, 0),
            (14, 6, 0.16, 8e-6, 2, 1),
            (16, 8, 0.32, 12e-6, 1, 0),
        ):
            seq = pp.Sequence(s)
            rf, gz, reph = L.slice_selective_excitation(s, 90, 5e-3)
            seq.add_block(rf, gz)
            e = L.add_epi_readout(
                seq,
                s,
                nx,
                ny,
                fov,
                dwell,
                extra_blocks=[pp.make_trapezoid("z", area=reph, system=s)],
                oversample=os_,
                extra=extra,
            )
            p = os.path.join(d, "e.seq")
            seq.write(p)
            k, t = _kspace(p)
            N = e["n_samples"]
            c = e["k0_index_even"]
            c_odd = e["k0_index_odd"]
            gaps = np.diff(_echo_times(t, c, c_odd)) * 1e6
            spread = float(np.ptp(gaps))
            worst = max(worst, spread)
            assert spread <= 0.1 and abs(gaps[0] - e["line_period"] * 1e6) <= 0.1, (
                f"echo times read back from the exported file: largest difference "
                f"between echo intervals: {spread:.2f} us (intervals {sorted(set(np.round(gaps, 2).tolist()))} us, line period {e['line_period'] * 1e6:.0f} us)"
            )
            u = np.arange(N)
            assert (
                c_odd == N - 1 - c
                and abs(e["read"].flat_time / 1e-5 - round(e["read"].flat_time / 1e-5)) < 1e-6
            )
            # the sample taken as the echo is the one at kx = 0, on both polarities
            for j in range(ny):
                want = (u - c) if j % 2 == 0 else (N - 1 - c - u)
                assert (
                    np.max(abs(k[j, :, 0] * os_ * fov - want)) < 2e-3
                    and abs(np.median(k[j, :, 1]) * fov - (j - ny // 2)) < 2e-3
                ), (nx, j)
            t_k0 = t[ny // 2, c if (ny // 2) % 2 == 0 else c_odd] - pp.calc_duration(rf, gz)
            assert abs(t_k0 - e["t_k0"]) < 1e-9, (t_k0, e["t_k0"])
            res.append(f"{nx}x{ny} dwell {dwell * 1e6:g} us: {gaps[0]:.3f} us")
        seq = pp.Sequence(s)
        e = L.add_epi_readout(seq, s, 30, 4, 0.30, 6e-6, echo_interval_s=0.6e-3)
        p = os.path.join(d, "e.seq")
        seq.write(p)
        k, t = _kspace(p)
        assert (
            np.max(abs(np.diff(_echo_times(t, e["k0_index_even"], e["k0_index_odd"])) - 0.6e-3))
            < 1e-10
            and e["line_period"] == e["echo_spacing"]
        )
    _raises(
        lambda: L.add_epi_readout(pp.Sequence(s), s, 20, 4, 0.30, 5e-6),
        "dwell 5 us",
        "even number of us",
    )
    print(
        f"add_epi_readout: echo times read back from the exported file; largest difference between echo intervals: {worst:.3f} us ("
        + "; ".join(res)
        + "); both polarities on the documented kx grid, t_k0 exact, echo_interval_s met; a dwell of 5 us is refused with the reason"
    )


def test_phase_above_one_turn_warns_once_and_keeps_the_pulse():
    # fresh processes with every warning shown: the single warning must come from the library's own flag, not from Python's filter
    head = (
        'import sys, json, warnings; warnings.simplefilter("always"); sys.path.insert(0, sys.argv[1])\n'
        "import numpy as np, pypulseq as pp, mrfoundry_seqlib as L\ns = L.make_system()\n"
    )
    code = (
        head
        + "inc = np.deg2rad(117.0); want = [0.5 * inc * n * (n + 1) for n in range(1, 21)]           # unwrapped quadratic RF spoiling\n"
        "got = [float(L.slice_selective_excitation(s, 15, 5e-3, phase_offset=p)[0].phase_offset) for p in want]\n"
        "rf, gz, area = L.slice_selective_excitation(s, 180, 4e-3, phase_offset=90)\n"
        "ref = pp.make_sinc_pulse(np.pi, slice_thickness=4e-3, duration=2e-3, apodization=0.5, time_bw_product=4, system=s, return_gz=True,\n"
        '                         delay=s.rf_dead_time, use="excitation", phase_offset=90)                # the same pulse from pypulseq\n'
        "small = L.slice_selective_excitation(s, 180, 4e-3, phase_offset=np.pi / 2)[0]\n"
        "print(json.dumps(dict(want=want, got=got, phase=float(rf.phase_offset), same_rf=bool(np.array_equal(rf.signal, ref[0].signal)\n"
        "      and rf.delay == ref[0].delay and rf.phase_offset == ref[0].phase_offset), same_gz=bool(gz.amplitude == ref[1].amplitude\n"
        "      and gz.flat_time == ref[1].flat_time), small=float(small.phase_offset))))\n"
    )
    o = _run([sys.executable, "-I", "-B", "-c", code, HERE])
    assert o.returncode == 0, (
        f"a phase above 2 pi must build the pulse, not raise: exit {o.returncode}, {o.stderr.strip().splitlines()[-1:]}"
    )
    r = json.loads(o.stdout)
    n_warn = o.stderr.count("UserWarning")
    text = (
        "phase_offset = 12.2522 is more than one turn; radians are expected (np.deg2rad(12.2522) = 0.2138). "
        "An unwrapped phase in radians is fine: this warning is printed once."
    )
    assert n_warn == 1 and text in o.stderr, (
        f"expected 1 warning for 19 calls with a phase above 2 pi, got {n_warn}: {o.stderr.strip()[:300]!r}"
    )
    turn = 2 * np.pi
    off = max(abs((g - w + np.pi) % turn - np.pi) for g, w in zip(r["got"], r["want"]))
    assert len(r["got"]) == 20 and off < 1e-12 and sum(w > turn for w in r["want"]) == 18, (
        off,
        r["want"][:4],
    )
    # the phase is kept as given
    assert r["phase"] == 90.0 and r["same_rf"] and r["same_gz"], r
    assert abs(r["small"] - np.pi / 2) < 1e-12
    # degrees passed for radians: the text names the argument and what np.deg2rad would give; hard_pulse shares the flag and keeps its phase too
    o = _run(
        [
            sys.executable,
            "-I",
            "-B",
            "-c",
            head + "L.slice_selective_excitation(s, 180, 4e-3, phase_offset=90)\n"
            'print(float(L.hard_pulse(s, 180, 1e-3, "refocusing", phase_rad=90)[0][0].phase_offset))\n',
            HERE,
        ]
    )
    assert (
        o.returncode == 0 and o.stdout.split() == ["90.0"] and o.stderr.count("UserWarning") == 1
    ), (o.returncode, o.stdout, o.stderr[-300:])
    assert (
        "phase_offset = 90 is more than one turn; radians are expected (np.deg2rad(90) = 1.5708)."
        in o.stderr
    ), o.stderr[-300:]
    print(
        "a phase above 2 pi builds the pulse (phase_offset=90 -> RF phase 90 rad as given, samples and gradient equal to pypulseq's "
        "make_sinc_pulse) and warns once per process: 20 unwrapped spoiling phases (18 above 2 pi) and one call with 90 -> 1 warning, phases right "
        f"modulo 2 pi within {off:.0e} rad; hard_pulse(phase_rad=90) keeps 90 rad"
    )


def test_slice_width():
    s = L.make_system()
    out = []
    for tbw, dur in ((2, 1e-3), (4, 2e-3)):
        rf0, gz0, _ = L.slice_selective_excitation(s, 10, 4e-3, duration=dur, tbw=tbw)
        f0 = _bloch_fwhm(rf0, gz0)
        # by default the gradient is the one of the nominal thickness
        assert abs(gz0.amplitude - tbw / (dur * 4e-3)) < 1e-6 * gz0.amplitude
        assert abs(L.slice_fwhm(rf0, gz0) - f0) <= 0.005 * f0, (tbw, f0, L.slice_fwhm(rf0, gz0))
        rf, gz, _ = L.slice_selective_excitation(
            s, 10, 4e-3, duration=dur, tbw=tbw, match_fwhm=True
        )
        f = _bloch_fwhm(rf, gz)
        assert abs(f - 4e-3) <= 0.01 * 4e-3 and abs(L.slice_fwhm(rf, gz) - f) <= 0.005 * f, (
            tbw,
            f,
            L.slice_fwhm(rf, gz),
        )
        out.append(
            f"tbw {tbw}: {f0 * 1e3:.3f} mm by default, {f * 1e3:.3f} mm with match_fwhm=True"
        )
    print(
        "slice width of a 4 mm request against a Bloch rotation simulation: "
        + "; ".join(out)
        + "; slice_fwhm agrees within 0.5 %"
    )


def test_dummy_count_and_line_loop():
    for flip, tr, t1, frac in (
        (12, 0.015, 0.4, 0.01),
        (30, 0.008, 1.2, 0.02),
        (5, 0.02, 0.25, 0.05),
        (60, 0.5, 1.0, 0.01),
        (110, 0.01, 0.8, 0.01),
    ):
        e1 = np.exp(-tr / t1)
        c = np.cos(np.deg2rad(flip))
        mss = (1 - e1) / (1 - e1 * c)
        mz = 1.0
        n = 0
        while abs(mz - mss) > frac * mss:  # forward recursion: excite, relax, count
            mz = 1 + (mz * c - 1) * e1
            n += 1
        got = L.dummy_count(flip, tr, t1, frac)
        assert got == n, (flip, tr, t1, frac, got, n)
    assert L.line_loop(3, 2) == [None, None, 0, 1, 2] and L.line_loop(2) == [0, 1]
    n = L.dummy_count(15, 0.02, 0.6, 0.03)
    judged = []
    # the checker's steady-state item on the exported file: n passes, n - 1 fails
    with tempfile.TemporaryDirectory() as d:
        for dm in (n, n - 1):
            seq, info = L.cartesian_gre(nx=8, ny=2, flip_deg=15, tr_s=0.02, dummies=dm)
            p, _ = L.export(seq, info, os.path.join(d, "a.seq"))
            rep, checks = C.measure(p, t1=[0.6], steady_state_tol=0.03)
            judged.append([c["pass"] for c in checks if "steady" in c["item"].lower()])
            assert rep["excitations_before_first_adc"] == dm
    assert judged == [[True], [False]], (n, judged)
    print(
        "dummy_count equals a forward recursion of excitation and T1 recovery for 5 cases (e.g. 12 deg, TR 15 ms, T1 0.4 s, 1 %: "
        f"{L.dummy_count(12, 0.015, 0.4, 0.01)} excitations); cartesian_gre(dummies={n}) passes the steady-state item of the checker at 3 % "
        f"(15 deg, TR 20 ms, T1 0.6 s) and dummies={n - 1} fails it; line_loop puts the dummy cycles first"
    )


def test_units_and_shortest_gradients():
    rng = np.random.default_rng(3)
    x = rng.uniform(-40, 40, 50)
    assert (
        L.mT_m_to_Hz_m(10.0) == 425760.0
        and L.mT_m_s_to_per_m(10.0 * 1e-3) == 425.76
        and abs(L.Hz_m_to_mT_m(425760.0) - 10.0) < 1e-12
    )
    assert (
        np.max(abs(L.Hz_m_to_mT_m(L.mT_m_to_Hz_m(x)) - x)) <= 4 * np.finfo(float).eps * 40
        and np.max(abs(L.per_m_to_mT_m_s(L.mT_m_s_to_per_m(x)) - x)) <= 4 * np.finfo(float).eps * 40
    )
    n = 0
    for s in (L.make_system(), L.make_system(max_grad_mT_m=15, max_slew_T_m_s=70)):
        for area in np.r_[rng.uniform(1, 400, 10), rng.uniform(400, 20000, 10)] * rng.choice(
            [-1, 1], 20
        ):
            g = pp.make_trapezoid("x", area=area, system=s)
            mine = L.shortest_trapezoid(area, s)
            assert abs(mine["duration_s"] - pp.calc_duration(g)) < 1e-9 and abs(
                mine["amplitude_Hz_m"] - g.amplitude
            ) < 1e-6 * abs(g.amplitude), (area, mine, g)
            assert abs(
                mine["amplitude_Hz_m"] * (mine["rise_s"] + mine["flat_s"]) - area
            ) < 1e-6 * abs(area)
            n += 1
        r = L.shortest_readout(48, 0.30, 25e-6, s)
        ev = pp.make_trapezoid("x", amplitude=1 / (0.30 * 25e-6), flat_time=48 * 25e-6, system=s)
        assert (
            abs(r["duration_s"] - pp.calc_duration(ev)) < 1e-9
            and abs(r["bandwidth_Hz"] - 40000.0) < 1e-6
            and abs(r["amplitude_Hz_m"] - ev.amplitude) < 1e-6
        ), (r, pp.calc_duration(ev))
    _raises(lambda: L.shortest_readout(48, 0.1, 6e-6, L.make_system()), "shortest dwell")
    print(
        f"units: 10 mT/m = 425760 Hz/m, 10 mT/m x 1 ms = 425.76 /m, round trips exact to rounding; shortest_trapezoid equals "
        f"pp.make_trapezoid(area=...) for {n} areas under two limits; shortest_readout equals the pypulseq event"
    )


def test_timeline_and_parts():
    s = L.make_system()
    tl = L.Timeline(s)
    rf, gz, reph = L.slice_selective_excitation(s, 20, 5e-3)
    c = L.rf_center_time(rf)
    tl.add(rf, gz, exc=c)
    assert abs(tl.t - pp.calc_duration(rf, gz)) < 1e-12 and tl.marks["exc"] == [c]
    # 3004.7 us after the RF centre, 300 us into the next block
    sh = tl.wait("exc", 3.0047e-3, ahead_s=0.3e-3, shift=True)
    assert abs(sh - 5e-6) < 1e-12 and abs((tl.t + 0.3e-3 + sh) - (c + 3.0047e-3)) <= 0.5e-6, (
        sh,
        tl.t,
    )
    _raises(lambda: tl.wait("exc", 6.0047e-3, ahead_s=0.3e-3, what="TE"), "TE", "5 us above")
    _raises(lambda: tl.wait("exc", 2e-3, what="TE"), "TE", "short by")
    ev, c180 = L.hard_pulse(s, 180, 1e-3, "inversion", shift_s=3e-6)
    assert (
        abs(c180 - (s.rf_dead_time + 3e-6 + 0.5e-3)) < 1e-12
        and abs(pp.calc_duration(*ev) / 1e-5 - round(pp.calc_duration(*ev) / 1e-5)) < 1e-9
    )
    blocks, cref, dur = L.refocusing_blocks(s, 500.0, 1e-3, slice_thickness_m=5e-3)
    assert (
        len(blocks) == 3
        and abs(dur - sum(pp.calc_duration(*b) for b in blocks)) < 1e-12
        and abs(cref - (1e-3 + L.rf_center_time(blocks[1][0]))) < 1e-12
    )
    assert abs(blocks[0][0].area - 500.0) < 1e-6 and blocks[1][0].use == "refocusing"
    _raises(
        lambda: L.refocusing_blocks(s, 500.0, 1e-3, slice_thickness_m=5e-3, shift_s=2e-6),
        "unbalances",
    )
    pre, ro, k0 = L.radial_spoke(s, 16, 0.16, 25e-6, np.pi / 2, 1e-3)
    assert [e.channel for e in ro if e.type == "trap"] == ["y"] and abs(
        k0 - L.adc_sample_time([e for e in ro if e.type == "adc"][0], 8)
    ) < 1e-12
    ge, gr = L.phase_encoding(s, 3, 16, 0.16, 1e-3, rewinder_s=1.5e-3)
    assert (
        abs(ge.area - (3 - 8) / 0.16) < 1e-6
        and abs(gr.area + ge.area) < 1e-6
        and abs(pp.calc_duration(gr) - 1.5e-3) < 1e-12
    )
    assert L.phase_encoding(s, None, 16, 0.16, 1e-3)[0].area == 0


def test_shifted_refocusing_pulse_warns_with_the_imbalance():
    s = L.make_system()
    out = []

    def sides(rf, gz):
        """Area (1/m) of the trapezoid gz before and after the RF centre, integrated from its four corner points."""
        t = gz.delay + np.cumsum([0.0, gz.rise_time, gz.flat_time, gz.fall_time])
        g = np.array([0.0, gz.amplitude, gz.amplitude, 0.0])
        tc = rf.delay + pp.calc_rf_center(rf)[0]

        def area(a, b):
            tt = np.r_[a, t[(t > a) & (t < b)], b]
            gg = np.interp(tt, t, g)
            return float(np.sum(np.diff(tt) * (gg[:-1] + gg[1:]) / 2))

        return area(t[0], tc), area(tc, t[-1])

    def call(use, thk, dur, tbw, shift):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            rf, gz, reph = L.slice_selective_excitation(
                s,
                90 if use == "excitation" else 180,
                thk,
                duration=dur,
                tbw=tbw,
                center_shift=shift,
                use=use,
            )
        return rf, gz, reph, [str(x.message) for x in w]

    for thk, dur, tbw, shift in (
        (5e-3, 2e-3, 4, 3e-6),
        (4e-3, 3e-3, 6, 7e-6),
        (2e-3, 1e-3, 2, 1.25e-3),
    ):
        rf, gz, _, msgs = call("refocusing", thk, dur, tbw, shift)
        before, after = sides(rf, gz)
        ext = np.ceil(shift / s.grad_raster_time - 1e-9) * s.grad_raster_time
        closed = gz.amplitude * (ext - 2 * shift)  # amplitude x (extension - 2 x shift)
        assert (
            abs(gz.amplitude - tbw / (dur * thk)) < 1e-6 * gz.amplitude
            and abs((after - before) - closed) < 1e-6
        ), (shift, after - before, closed)
        assert len(msgs) == 1, (
            f"refocusing pulse shifted by {shift * 1e6:g} us: slice gradient area after minus before the RF centre = {after - before:.4g} 1/m "
            f"({(after - before) * thk:.4g} cycles across {thk * 1e3:g} mm), {len(msgs)} warning(s)"
        )
        m = re.search(
            r"area after the RF centre minus area before it = (-?[0-9.e+-]+) 1/m \((-?[0-9.e+-]+) cycles across the ([0-9.]+) mm slice\)",
            msgs[0],
        )
        assert (
            m
            and abs(float(m.group(1)) - closed) <= 1e-5 * abs(closed)
            and abs(float(m.group(2)) - closed * thk) <= 1e-5 * abs(closed * thk)
            and abs(float(m.group(3)) - thk * 1e3) < 1e-9
            and "split_interval" in msgs[0]
            and "adc_shift" in msgs[0]
        ), msgs[0]
        # the same shift on an excitation: no warning, and rephase_area is minus the area after the RF centre; an inversion acts on Mz: no warning
        rf, gz, reph, msgs = call("excitation", thk, dur, tbw, shift)
        assert not msgs and abs(reph + sides(rf, gz)[1]) < 1e-6, (msgs, reph)
        rf_i, gz_i, _, msgs = call("inversion", thk, dur, tbw, shift)
        assert not msgs and abs((sides(rf_i, gz_i)[1] - sides(rf_i, gz_i)[0]) - closed) < 1e-6, msgs
        out.append(
            f"{shift * 1e6:g} us: {closed:.4g} 1/m = {closed * thk:.3g} cycles across {thk * 1e3:g} mm"
        )
    # balanced cases give no warning: no shift, and a shift of half the gradient raster (the flat top grows by twice the shift)
    for shift in (0.0, s.grad_raster_time / 2):
        rf, gz, _, msgs = call("refocusing", 5e-3, 2e-3, 4, shift)
        before, after = sides(rf, gz)
        assert not msgs and abs(after - before) < 1e-6, (shift, msgs, after - before)
    print(
        'slice_selective_excitation(use="refocusing", center_shift > 0) warns once with the slice gradient imbalance about the RF centre, equal to amplitude x '
        "(extension - 2 x shift) and to the areas integrated from the returned gradient ("
        + "; ".join(out)
        + "); no warning for an excitation (rephase_area covers it), "
        "an inversion, no shift, or a shift of half the gradient raster"
    )


def test_through_slice():
    x = np.array([0.0, 0.01, 0.02])
    y = np.array([0.0, 0.0, 0.01])
    rho = np.array([1.0, 2.0, 0.5])
    t1 = np.array([0.3, 0.5, 0.8])
    X, Y, Z, R, T1 = L.through_slice(x, y, rho, 6e-3, 6, t1)
    assert (
        X.shape == Y.shape == Z.shape == R.shape == T1.shape == (18,)
        and abs(R.sum() - rho.sum()) < 1e-12
    )
    assert (
        np.allclose(np.unique(Z), (np.arange(6) + 0.5) * 1e-3 - 3e-3)
        and np.allclose(X[:3], x)
        and np.allclose(T1[3:6], t1)
        and np.allclose(Z[:3], -2.5e-3)
    )
    # a spoiler of 4 cycles across the 6 mm cancels the summed signal
    spread = abs(np.exp(2j * np.pi * 4 / 6e-3 * Z) @ R) / R.sum()
    assert spread < 1e-12, spread


# what _setup_scenario found: filled by its first call, read by the two tests that use it
_SETUP = {}


def _setup_scenario():
    """One install with a stub Julia, a second start during it, a failing install; the status command at every stage."""
    if _SETUP:
        return _SETUP
    sh = os.path.join(HERE, "setup_koma_julia.sh")
    status = [
        sys.executable,
        "-I",
        "-S",
        "-B",
        os.path.join(HERE, "mrfoundry_seqlib.py"),
        "--sim-status",
    ]
    R = _SETUP
    with tempfile.TemporaryDirectory() as d:
        R["dry"] = _run(["sh", sh, os.path.join(d, "kj"), "--dry-run"])
        R["dry_files"] = os.listdir(d)
        if R["dry"].returncode == 2:
            return R  # platform without a Julia download
        jl = os.path.join(d, "kj", "julia-1.10.10", "bin", "julia")
        os.makedirs(os.path.dirname(jl))
        R["jl"] = jl

        def stub(body):
            with open(jl, "w") as f:
                f.write("#!/bin/sh\n" + body + "\n")
            os.chmod(jl, 0o755)

        def load():
            path = os.path.join(d, "koma_status.json")
            return json.load(open(path)) if os.path.exists(path) else {}

        R["s_none"] = _run(status, cwd=d)
        stub('sleep 3; echo "KomaMRICore 0.13.99 ready"')
        first = subprocess.Popen(
            ["sh", sh, "kj"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        R["pid"] = first.pid
        for _ in range(50):  # until the first has written its state (at most 2.5 s)
            if os.path.exists(os.path.join(d, "koma_status.json")):
                break
            time.sleep(0.05)
        R["first_running"] = first.poll() is None
        R["second"] = _run(["sh", sh, "kj"], cwd=d)
        R["s_installing"] = _run(status, cwd=d)
        R["first_out"], _ = first.communicate(timeout=60)
        R["first_code"] = first.returncode
        R["st_ready"] = load()
        R["lock_after_ready"] = os.path.exists(os.path.join(d, "koma_setup.lock"))
        R["s_ready"] = _run(status, cwd=d)
        stub('echo "ERROR: package \\"KomaMRICore\\" not found [stub]" >&2; exit 1')
        R["third"] = _run(["sh", sh, "kj"], cwd=d)
        R["st_failed"] = load()
        R["lock_after_failed"] = os.path.exists(os.path.join(d, "koma_setup.lock"))
        R["s_failed"] = _run(status, cwd=d)
        json.dump(
            dict(R["st_failed"], stage="installing", pid=first.pid),
            open(os.path.join(d, "koma_status.json"), "w"),
        )
        R["s_dead"] = _run(status, cwd=d)
    return R


def test_setup_script_lock_and_status_file():
    R = _setup_scenario()
    o = R["dry"]
    assert (
        o.returncode in (0, 2)
        and ("julialang-s3.julialang.org" in o.stdout or "unsupported" in o.stderr)
        and R["dry_files"] == []
    ), (o.stdout, o.stderr)
    if o.returncode == 2:
        return "setup_koma_julia.sh: " + o.stderr.strip()
    second = R["second"]
    assert (
        R["first_running"]
        and second.returncode == 3
        and f"pid {R['pid']}" in second.stderr
        and "not starting a second one" in second.stderr
    ), (
        f"a second setup_koma_julia.sh started while the first was running: exit {second.returncode}, stderr {second.stderr.strip()[-200:]!r}"
    )
    assert R["first_code"] == 0 and "MRFOUNDRY_JULIA=" in R["first_out"], R["first_out"]
    st = R["st_ready"]
    assert (
        set(st)
        >= {"stage", "pid", "start", "end", "error", "julia", "project", "depot", "log", "versions"}
        and st["stage"] == "ready"
    ), st
    assert (
        st["julia"] == R["jl"]
        and st["project"].endswith("/kj/env")
        and st["versions"] == {"julia": "1.10.10", "KomaMRICore": "0.13.99"}
        and st["end"] >= st["start"]
    )
    st = R["st_failed"]
    assert (
        R["third"].returncode == 1 and st["stage"] == "failed" and "not found [stub]" in st["error"]
    ), (R["third"].returncode, st)
    assert not R["lock_after_ready"] and not R["lock_after_failed"]


def test_sim_status_command():
    R = _setup_scenario()
    if R["dry"].returncode == 2:
        return "setup_koma_julia.sh: " + R["dry"].stderr.strip()
    # python -I -S: no site-packages, so the answer cannot depend on numpy, pypulseq or Julia
    o = R["s_none"]
    assert (
        o.returncode == 0
        and "simulator: not started" in o.stdout
        and "setup_koma_julia.sh" in o.stdout
    ), (
        f"--sim-status without numpy: exit {o.returncode}, {(o.stdout + o.stderr).strip().splitlines()[-1:]}"
    )
    o = R["s_installing"]
    assert "simulator: installing since" in o.stdout and f"pid {R['pid']}" in o.stdout, o.stdout
    o = R["s_ready"]
    assert (
        "simulator: ready" in o.stdout
        and R["jl"] in o.stdout
        and "backend='julia'" in o.stdout
        and "komamripy" in o.stdout
    ), o.stdout
    o = R["s_failed"]
    assert "simulator: failed" in o.stdout and "not found [stub]" in o.stdout, o.stdout
    o = R["s_dead"]
    assert "simulator: failed" in o.stdout and "no longer running" in o.stdout, o.stdout


def test_simulation_calls_with_a_stub_simulator():
    saved = sys.modules.get("komamripy")
    sys.modules["komamripy"] = _fake_komamripy()
    cwd = os.getcwd()
    # a real install is not used here
    named = {
        k: os.environ.pop(k)
        for k in ("MRFOUNDRY_JULIA", "MRFOUNDRY_KOMA_PROJECT")
        if k in os.environ
    }
    with tempfile.TemporaryDirectory() as d:
        try:
            os.chdir(d)
            seq, info = L.cartesian_gre(nx=12, ny=6, fov_m=0.30, dummies=1)
            p, _ = L.export(seq, info, "g.seq")
            x, y, rho = _disc_object(12, 0.025, [(4, 7, 6, 1.0)])
            args = (x, y, np.zeros_like(x), rho, np.full(rho.shape, 0.5), np.full(rho.shape, 0.05))
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                out = L.simulate_with_koma(p, *args)
            lines = buf.getvalue().splitlines()
            nspin = int((rho > 0).sum())
            assert (
                len(lines) == 2
                and f"{nspin} spins x 72 ADC samples" in lines[0]
                and lines[1].startswith("KomaMRI: done in")
                and lines[1].endswith(" s")
            ), lines
            assert (
                out["samples"].shape == (6, 12)
                and out["k"].shape == (6, 12, 3)
                and out["t"].shape == (6, 12)
            )
            run = json.load(open("koma_status.json"))["last_run"]
            assert (
                run["spins"] == nspin and run["adc_samples"] == 72 and run["backend"] == "komamripy"
            ), run
            grid = L.kspace_grid(out["samples"], out["k"], 0.30, (6, 12))[0]
            assert grid.shape == (6, 12)
            with contextlib.redirect_stdout(buf):
                dd = L.replay_check(p, out["samples"] * np.exp(0.4j), *args)
                try:
                    L.replay_check(p, np.conj(out["samples"]), *args)
                    raise RuntimeError("a conjugated delivery passed")
                except AssertionError:
                    pass
            text = buf.getvalue()
            assert (
                dd < 1e-12
                and "at that rate" in text
                and "\nPASS replay check" in text
                and "\nFAIL replay check" in text
            ), text
            # backend='julia' through a stub executable that writes the same ideal signal; paths from koma_status.json
            env = os.path.join(d, "kj", "env")
            os.makedirs(env)
            jl = os.path.join(d, "julia_stub")
            with open(os.path.join(d, "stub.py"), "w") as f:
                f.write(
                    "import sys, numpy as np\nsys.path.insert(0, %r)\nimport test_seqlib as T\nseq, fin, fout = sys.argv[3:6]\n"
                    "raw = np.fromfile(fin, np.float64, offset=8); n = int(np.fromfile(fin, np.int64, 1)[0]); a = raw.reshape(8, n)\n"
                    "T._ideal_signal(seq, a[0], a[1], a[2], a[3]).astype(np.complex128).tofile(fout)\n"
                    % HERE
                )
            with open(jl, "w") as f:
                f.write(
                    f'#!/bin/sh\nshift\nexec "{sys.executable}" -I -B "{os.path.join(d, "stub.py")}" x "$@" 2>/dev/null\n'
                )
            os.chmod(jl, 0o755)
            json.dump(
                {"stage": "ready", "julia": jl, "project": env}, open("koma_status.json", "w")
            )
            with contextlib.redirect_stdout(buf):
                oj = L.simulate_with_koma(p, *args, backend="julia")
            assert (
                L.relative_difference_up_to_phase(oj["samples"], out["samples"]) < 1e-12
                and json.load(open("koma_status.json"))["last_run"]["backend"] == "julia"
            )
            os.remove("koma_status.json")
            try:
                with contextlib.redirect_stdout(buf):
                    L.simulate_with_koma(p, *args, backend="julia")
                raise AssertionError("no error without a Julia")
            except RuntimeError as e:
                # no Julia named: says how to get one
                assert "--sim-status" in str(e) and "MRFOUNDRY_JULIA" in str(e), e
            # the example pipeline end to end on the stub
            spec = importlib.util.spec_from_file_location(
                "example_pipeline_under_test", os.path.join(HERE, "example_pipeline.py")
            )
            ex = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(ex)
            code, text = _main(ex.main, ["example_pipeline.py", "--out", os.path.join(d, "demo")])
            rep = json.load(open(os.path.join(d, "demo", "report.json")))
            assert (
                code == 0
                and rep["image_object_correlation"] > 0.98
                and rep["replay_relative_difference"] < 1e-9
                and all(rep["checks"].values())
            ), (code, text[-800:])
            assert sorted(os.listdir(os.path.join(d, "demo"))) == [
                "object.npz",
                "recon.npz",
                "report.json",
                "sequence.seq",
                "sequence.spec.json",
                "simulation.npz",
                "waveforms.png",
            ]
        finally:
            os.chdir(cwd)
            os.environ.update(named)
            if saved is None:
                sys.modules.pop("komamripy", None)
            else:
                sys.modules["komamripy"] = saved
    print(
        f'simulate_with_koma on a stub simulator: prints "{lines[0]}" before and the seconds after, stores the run in koma_status.json and '
        "prints an estimate at the next call; replay_check prints PASS for the delivered samples and FAIL for conjugated ones; backend julia reads "
        "its paths from koma_status.json and gives the same samples; example_pipeline.py runs end to end"
    )


def test_komamri_if_installed():
    try:
        import komamripy  # noqa: F401
    except ImportError:
        return "komamripy is not installed: KomaMRI itself (sign convention, orientation, both backends) is not tested"
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as d:
        try:
            os.chdir(d)
            n = 32
            fov = 0.2
            seq, info = L.cartesian_gre(nx=n, fov_m=fov)
            c, _ = L.export(seq, info, "cart.seq")
            x, y, rho = _disc_object(n, fov / n, [(12, 18, 36, 1.0), (22, 10, 9, 0.5)])
            # T2 << TR: point isochromats cannot be gradient-spoiled
            args = (x, y, np.zeros_like(x), rho, np.full(rho.shape, 0.3), np.full(rho.shape, 0.005))
            out = L.simulate_with_koma(c, *args)
            s0 = out["samples"]
            grid = L.kspace_grid(s0, out["k"], fov, (n, n))[0]
            img = abs(np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(grid))))
            corr = np.corrcoef(img.ravel(), rho.ravel())[0, 1]
            assert corr > 0.98, f"orientation or centring mismatch: {corr}"
            x0, y0 = 0.035, -0.02
            # T2 << TR: no echoes from earlier TRs
            one = L.simulate_with_koma(c, [x0], [y0], [0.0], [1.0], [1.0], [0.005])
            kk = one["k"]
            pred = np.exp(-2j * np.pi * (kk[..., 0] * x0 + kk[..., 1] * y0))
            ph = one["samples"] / abs(one["samples"])
            d_ok = L.relative_difference_up_to_phase(ph, pred)
            d_conj = L.relative_difference_up_to_phase(np.conj(ph), pred)
            assert d_ok < 0.05 and d_conj > 0.5, (d_ok, d_conj)
            L.replay_check(c, s0 * np.exp(-1.1j), *args)
            for bad, name in [
                (np.conj(s0), "conjugated"),
                (2 * s0, "rescaled"),
                (s0[::-1], "reversed ADC order"),
            ]:
                try:
                    L.replay_check(c, bad, *args)
                    raise RuntimeError(name + " passed")
                except AssertionError:
                    pass
            msg = f"KomaMRI: image/object correlation {corr:.4f}; one off-centre spin follows exp(-2 pi i k.r) ({d_ok:.1e}, conjugated {d_conj:.2f}); replay check fails conjugated, rescaled and reversed deliveries"
            julia, project = (
                os.environ.get("MRFOUNDRY_JULIA"),
                os.environ.get("MRFOUNDRY_KOMA_PROJECT"),
            )
            if not (julia and project):
                print(msg)
                return "Julia backend against komamripy: MRFOUNDRY_JULIA and MRFOUNDRY_KOMA_PROJECT are not set"
            oj = L.simulate_with_koma(c, *args, backend="julia", julia=julia, julia_project=project)
            dj = L.relative_difference_up_to_phase(oj["samples"], s0)
            assert dj < 1e-9, dj
            print(msg + f"; Julia backend equals komamripy ({dj:.1e})")
        finally:
            os.chdir(cwd)


def main():
    """Run every test_ function of this file in the order of definition: one PASS, FAIL or NOT CHECKED line each.
    A test returns the reason when a part that needs an optional tool (KomaMRI, Julia) could not run. CI lists
    such a line and does not fail on it; a SKIPPED line is for a missing requirement and fails CI."""
    if len(sys.argv) > 1:
        print(
            "usage: python test_seqlib.py   (no arguments; helper documentation: python mrfoundry_seqlib.py --api)"
        )
        return 2
    warnings.simplefilter("ignore")
    failed = 0
    t0 = time.time()
    for name, fn in [(k, v) for k, v in globals().items() if k.startswith("test_") and callable(v)]:
        try:
            not_checked = fn()
        except Exception as e:
            failed += 1
            print(f"FAIL {name}: {type(e).__name__}: {str(e)[:700]}")
        else:
            print(f"NOT CHECKED {name}: {not_checked}" if not_checked else f"PASS {name}")
    print(
        f"{'FAILED: ' + str(failed) + ' test(s)' if failed else 'all mrfoundry_seqlib tests passed'} ({time.time() - t0:.0f} s)"
    )
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
