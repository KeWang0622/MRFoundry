#!/usr/bin/env python3
"""Recovery check: plant a known map in a copy of the inputs, run the delivered entrypoint on it, compare.

  python recover_check.py --template decay|recovery|adc > recover.json     # the declaration to fill in
  python recover_check.py recover.json [--root DIR] [--python EXE] [--timeout S] [--keep] [--strict]

Conventions: every path of the declaration is relative to --root (default: the current folder), as for
finish_check.py --rerun / --inputs. The entrypoint runs in a fresh folder outside the workspace that holds the
scripts named in the command, the local modules they import and a copy of the inputs in which ONLY the signal
array is replaced (same file names, shape, type and protocol); every such folder is removed at the end.
noise_sigma is the SD of ONE real component of the noise, in signal units. All knowledge of the data layout
comes from the declaration; tol_rel has no default. The forward models are the closed forms of this file.

What is planted: three regions (four in a volume) of unequal size and position that cover the whole grid. Every
voxel keeps the RMS amplitude of its real signal, so background stays background; the values are the 10th, 50th
and 90th percentile of the delivered result (weighted by signal energy); the noise has the declared SD. A voxel
counts in a comparison by its signal energy, and only where the delivered result has a value. A second plant
multiplies the protocol values in the copied file by a factor and scales the truth so that the signal array
stays the same.

Lines (one per comparison, the verdict last; exit 0 RECOVERY PASS, 1 any FAIL, 2 a declaration that cannot be
used). If nothing could be compared although the declaration is usable (result on another grid than the signal,
entrypoint stops on the planted copy, protocol cannot measure the values), no PASS or FAIL line is printed, the
last line starts with NOT CHECKED and the exit status is 0 (2 with --strict):
  orientation          the planted regions come back where they were put; a transpose or flip is named
  factor               estimate / planted per region; a power of 1000 names the unit, a common factor a scale
  bias                 median estimate / planted - 1 per region against tol_rel
  protocol dependence  the result follows the scaled protocol values (second plant)
  NOT CHECKED          what the model does not plant, and what could not be compared
The check proves the entrypoint on the planted case at the operating point, not the result on the real data.
Models: decay S = S0 exp(-t / T); recovery S = a - b exp(-t / T1); adc S = S0 exp(-b D). Formats: .npy, .npz,
.json; NIfTI if nibabel is installed. Decision rules: --api run_check.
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
import ast
import itertools
import json
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from types import SimpleNamespace
import numpy as np

_TIME = {"s": 1.0, "ms": 1e-3, "us": 1e-6}
_RATE = {"1/s": 1.0, "Hz": 1.0, "1/ms": 1e3}
_BVAL = {"s/mm2": 1.0, "ms/um2": 1e3, "s/m2": 1e-6}
_DIFF = {"mm2/s": 1.0, "um2/ms": 1e-3, "um2/s": 1e-6, "cm2/s": 1e2, "m2/s": 1e6}
# per model: the equation, the protocol values (name, units), and per estimate (units, power p: result ~ protocol ** p)
MODELS = {
    "decay": dict(
        equation="S = S0 exp(-t / T)",
        protocol=("times t", _TIME),
        estimates={"time": (_TIME, 1), "rate": (_RATE, -1)},
        not_planted="a second component or an offset in a voxel, stimulated echoes and B1, partial volume, motion",
    ),
    "recovery": dict(
        equation="S = a - b exp(-t / T1)",
        protocol=("times t", _TIME),
        estimates={"time": (_TIME, 1), "rate": (_RATE, -1)},
        not_planted="b / a other than the declared one, recovery that differs between samples, B1 and slice profile, "
        "partial volume, motion",
    ),
    "adc": dict(
        equation="S = S0 exp(-b D)",
        protocol=("b-values", _BVAL),
        estimates={"diffusivity": (_DIFF, -1)},
        not_planted="dependence on direction, decay that is not mono-exponential (kurtosis, perfusion fraction), partial "
        "volume, motion, distortion",
    ),
}
_KEYS = {
    "": (
        "model",
        "estimate",
        "b_over_a",
        "entrypoint",
        "inputs",
        "signal",
        "protocol",
        "result",
        "noise_sigma",
        "tol_rel",
    ),
    "signal": ("file", "key", "axis", "kind"),
    "protocol": ("file", "key", "values", "unit"),
    "result": ("file", "key", "unit", "delivered"),
}
_KINDS = ("magnitude", "signed", "complex")
_SCRIPTS = (".py", ".jl", ".m", ".sh", ".R")
_Z_FAIL, _Z_PLACE, _N_SE, _STEP = 3.0, 4.0, 8, 2.0  # derived in the docstring of run_check
# percentiles of the delivered result that are planted
_PCT = {3: (10, 50, 90), 4: (10, 37, 63, 90)}


class _Unusable(ValueError):
    """The declaration cannot be used (exit status 2)."""


class _NotCompared(Exception):
    """The declaration is usable but nothing can be compared; args: the reason, and the reason in a few words."""


def _not_compared(lines, reason, short):
    """The two lines that end a run in which nothing was compared (no PASS, no FAIL line); returns status 2."""
    lines.append(f"NOT CHECKED recovery: {reason}")
    lines.append(
        f"NOT CHECKED: recovery could not be compared ({short}); add --range for the map to the finish check"
    )
    return 2


def _entry_fails(why):
    """The FAIL line of an entrypoint that does not run on the unchanged inputs."""
    return f"FAIL entrypoint on an unchanged copy of the inputs in a clean folder: {why}"


# ---- forward models (closed forms; no fitting code) -------------------------------------------------------------
def signal_decay(t, T, s0=1.0):
    """S = s0 exp(-t / T): mono-exponential decay (T2 over spin-echo times, T2* over gradient-echo times).
    t: times after excitation; T: decay time in the unit of t; s0: signal at t = 0. t and T broadcast; returns
    the signal with the broadcast shape."""
    return s0 * np.exp(-np.asarray(t, float) / np.asarray(T, float))


def signal_recovery(t, T1, a=1.0, b=2.0):
    """S = a - b exp(-t / T1): signed longitudinal recovery (b = 2 a: perfect inversion; b = a: saturation).
    t: times after the inversion or saturation; T1 in the unit of t; a: signal at full recovery; b: a minus the
    signal at t = 0. t and T1 broadcast; returns the signed signal (take abs for magnitude data)."""
    return a - b * np.exp(-np.asarray(t, float) / np.asarray(T1, float))


def signal_adc(b, D, s0=1.0):
    """S = s0 exp(-b D): mono-exponential diffusion decay, the same for every direction.
    b: b-values; D: diffusivity in the inverse unit of b (s/mm2 and mm2/s); s0: signal at b = 0. b and D
    broadcast; returns the signal with the broadcast shape."""
    return s0 * np.exp(-np.asarray(b, float) * np.asarray(D, float))


def _unit_signal(cfg, x, value):
    """Model signal of unit amplitude; x (n,) protocol values, value (...) result values, both in base units."""
    v = np.asarray(value, float)[..., None]
    if cfg.model == "adc":
        return signal_adc(x, v)
    T = v if cfg.estimate == "time" else 1.0 / v
    return signal_decay(x, T) if cfg.model == "decay" else signal_recovery(x, T, 1.0, cfg.b_over_a)


# ---- the planted object ----------------------------------------------------------------------------------------
def _n_regions(nd):
    """Number of planted regions on a grid with nd axes."""
    return 4 if nd == 3 else 3


def planted_regions(weights):
    """Label map 1..K of the planted regions on the grid of `weights` (K = 3; 4 for a 3-D grid).
    weights: non-negative array with 1 to 3 axes, the signal energy of each voxel (ones: every voxel counts
    the same); at least K voxels must have weight. Region 1 holds the voxels whose axis-0 index lies below the
    index under which 30 % of the total weight lies; region 2 those of the rest below the 60 % point of axis 1
    (40 % in 3-D); region 3 the rest (in 3-D: below the 60 % point of axis 2, region 4 the rest). A 1-D grid is
    cut at 25 % and 70 %. The cuts are unequal on purpose: on a symmetric object every flip and every axis
    permutation moves more than a fifth of the weight into another region. Returns an int array of the shape
    of weights (voxels without weight are labelled by their position like the others)."""
    w = np.asarray(weights, float)
    nd = w.ndim
    if nd not in (1, 2, 3):
        raise _Unusable(
            f"the signal has {nd} axes besides the contrast axis (singleton axes not counted); 1 to 3 can be planted"
        )
    k_regions = _n_regions(nd)
    n = int(np.count_nonzero(w > 0))
    if n < k_regions:
        raise _Unusable(
            f"only {n} voxels with signal to plant in; {k_regions} regions need at least one each"
        )
    below = []  # per axis: share of the weight at smaller indices
    for k in range(nd):
        wk = w.sum(axis=tuple(a for a in range(nd) if a != k))
        below.append(
            (np.concatenate([[0.0], np.cumsum(wk)[:-1]]) / wk.sum()).reshape(
                [-1 if a == k else 1 for a in range(nd)]
            )
        )
    if nd == 1:
        lab = 1 + (below[0] >= 0.25) + (below[0] >= 0.70)
    else:
        lab = np.full(w.shape, nd + 1)
        for k, cut in reversed(list(enumerate((0.30, 0.60) if nd == 2 else (0.30, 0.40, 0.60)))):
            lab[np.broadcast_to(below[k] < cut, w.shape)] = k + 1
    lab = np.broadcast_to(lab, w.shape).astype(int)
    if np.any(np.bincount(lab.ravel(), weights=w.ravel(), minlength=k_regions + 1)[1:] <= 0):
        # too few or too thin for the cuts: split in storage order
        flat = np.flatnonzero(w.ravel() > 0)
        edges = np.maximum(
            np.round(
                np.cumsum((0.30, 0.42, 0.28) if k_regions == 3 else (0.30, 0.28, 0.25, 0.17)) * n
            ),
            np.arange(1, k_regions + 1),
        )
        lab = np.ones(w.size, int)
        lab[flat] = 1 + np.searchsorted(
            np.minimum(edges, n - k_regions + np.arange(1, k_regions + 1))[:-1],
            np.arange(n),
            side="right",
        )
        lab = lab.reshape(w.shape)
    return lab


def _transforms(nd):
    """Every axis permutation followed by flips; the first one is the identity."""
    return [
        (perm, tuple(k for k in range(nd) if fl[k]))
        for perm in itertools.permutations(range(nd))
        for fl in itertools.product((False, True), repeat=nd)
    ]


def _apply(a, g):
    a = np.transpose(a, g[0])
    return np.flip(a, g[1]) if g[1] else a


def _undo(a, g):
    return np.transpose(np.flip(a, g[1]) if g[1] else a, np.argsort(g[0]))


def _name(g):
    nd = len(g[0])
    parts = []
    if g[0] != tuple(range(nd)):
        parts.append("transpose" if nd == 2 else f"axes reordered to {g[0]}")
    parts += [f"flip of axis {k}" for k in g[1]]
    return " and ".join(parts) or "no change"


def _placements(est, labels, w, transforms, rng, power):
    """Per transform: share of the weight w whose rank class (voxels sorted by estimate, classes as heavy as the
    regions, lowest planted value first) equals the label, with labels and w moved by the transform. power 1
    (the estimate is a time): sorted by -1 / estimate, so that a negative time counts as slower than any positive."""
    idx = np.flatnonzero((np.isfinite(est) & (est != 0)).ravel())
    idx = idx[rng.permutation(idx.size)]  # ties: at random
    key = est.ravel()[idx]
    idx = idx[np.argsort(key if power < 0 else -1.0 / key, kind="stable")]
    out = []
    for g in transforms:
        lab = _apply(labels, g).ravel()[idx]
        ww = _apply(w, g).ravel()[idx]
        edges = np.cumsum(np.bincount(lab, weights=ww, minlength=labels.max() + 1)[1:])
        classes = 1 + np.searchsorted(edges[:-1], np.cumsum(ww) - 0.5 * ww, side="right")
        out.append(float(ww[classes == lab].sum() / w.sum()))
    return out


def _wpercentile(v, w, q):
    o = np.argsort(v)
    v = np.asarray(v, float)[o]
    w = np.asarray(w, float)[o]
    return np.interp(np.asarray(q, float) / 100.0, (np.cumsum(w) - 0.5 * w) / w.sum(), v)


def _predicted_se(cfg, x, value, amp, sigma, n):
    """Cramer-Rao bound (Gaussian noise of SD sigma, amplitude free) of the relative SE of a median of n voxels
    whose signal has the RMS amplitude amp over the samples."""
    with np.errstate(all="ignore"):
        f = _unit_signal(cfg, x, value)
        rms = np.sqrt(np.mean(f**2))
        if not np.isfinite(rms) or rms <= 0:
            return np.inf
        f = f / rms
        h = 1e-4
        d = (
            (_unit_signal(cfg, x, value * (1 + h)) - _unit_signal(cfg, x, value * (1 - h)))
            / (2 * h)
            / rms
        )
        nr = np.linalg.norm(d - f * (f @ d) / (f @ f)) * amp
    return 1.2533 * sigma / nr / np.sqrt(n) if np.isfinite(nr) and nr > 1e-9 * amp else np.inf


# ---- files ------------------------------------------------------------------------------------------------------
def _nibabel():
    try:
        import nibabel
    except ImportError:
        raise _Unusable(
            "a NIfTI file is declared but nibabel is not installed in this interpreter: install it, or declare .npy / .npz files"
        )
    return nibabel


def _json_get(obj, key, where):
    for part in [] if key in (None, "") else str(key).split("/"):
        if isinstance(obj, dict) and part in obj:
            obj = obj[part]
        elif isinstance(obj, list) and part.isdigit() and int(part) < len(obj):
            obj = obj[int(part)]
        else:
            raise _Unusable(
                f"{where}: no key {key!r}"
                + (f"; the keys are {sorted(obj)}" if isinstance(obj, dict) else "")
            )
    return obj


def _load(path, key, where):
    """Array (or JSON value) stored in path under key; raises _Unusable with a message that names `where`."""
    path = Path(path)
    name = path.name.lower()
    if not path.is_file():
        raise _Unusable(f"{where}: no file {path}")
    try:
        if name.endswith(".npy"):
            return np.load(path, allow_pickle=False)
        if name.endswith(".npz"):
            with np.load(path, allow_pickle=False) as z:
                if key not in z.files:
                    raise _Unusable(
                        f'{where}: {path.name} holds the arrays {z.files}; declare one of them as "key"'
                    )
                return z[key]
        if name.endswith(".json"):
            return _json_get(json.loads(path.read_text()), key, f"{where}: {path.name}")
        if name.endswith((".nii", ".nii.gz")):
            return np.asanyarray(_nibabel().load(str(path)).dataobj)
    except _Unusable:
        raise
    except Exception as e:  # noqa: BLE001
        raise _Unusable(f"{where}: cannot read {path.name} ({type(e).__name__}: {e})")
    raise _Unusable(f"{where}: {path.name}: the formats are .npy, .npz, .json and NIfTI")


def _load_result(cfg, path, where):
    """The result array stored in path, without singleton axes, in base units."""
    return np.squeeze(np.asarray(_load(path, cfg.res_key, where), float)) * cfg.res_unit


def _patch(path, changes):
    """Replace the entries {key: array} of a .npy, .npz, .json or NIfTI file; everything else in it stays."""
    path = Path(path)
    name = path.name.lower()
    if name.endswith(".npy"):
        with open(path, "wb") as f:
            np.save(f, next(iter(changes.values())))
    elif name.endswith(".npz"):
        with np.load(path, allow_pickle=False) as z:
            arrays = {k: z[k] for k in z.files}
        with zipfile.ZipFile(path) as zf:
            packed = any(i.compress_type != zipfile.ZIP_STORED for i in zf.infolist())
        arrays.update(changes)
        with open(path, "wb") as f:
            (np.savez_compressed if packed else np.savez)(f, **arrays)
    elif name.endswith(".json"):
        obj = json.loads(path.read_text())
        for key, val in changes.items():
            parts = [] if key in (None, "") else str(key).split("/")
            if not parts:
                obj = val
                continue
            node = obj
            for part in parts[:-1]:
                node = node[int(part)] if isinstance(node, list) else node[part]
            node[int(parts[-1]) if isinstance(node, list) else parts[-1]] = val
        path.write_text(json.dumps(obj))
    else:
        nib = _nibabel()
        img = nib.load(str(path))
        nib.save(
            img.__class__(np.asarray(next(iter(changes.values()))), img.affine, img.header),
            str(path),
        )


def _cast(a, like):
    """a in the type of the array `like` (integers rounded and clipped to their range)."""
    dt = like.dtype
    if np.issubdtype(dt, np.integer):
        info = np.iinfo(dt)
        return np.clip(np.rint(a.real), info.min, info.max).astype(dt)
    return a.astype(dt) if np.iscomplexobj(like) else np.asarray(a.real).astype(dt)


def _scaled_protocol(stored, factor):
    """The stored protocol values times factor, in the stored shape; integers stay integers where they can."""
    if isinstance(stored, np.ndarray):
        new = stored.astype(float) * factor
        if np.issubdtype(stored.dtype, np.integer):
            return np.rint(new).astype(stored.dtype) if np.allclose(new, np.rint(new)) else new
        return new.astype(stored.dtype)

    def one(v):
        w = v * factor
        return int(round(w)) if isinstance(v, int) and abs(w - round(w)) < 1e-9 else float(w)

    def walk(o):
        return [walk(i) for i in o] if isinstance(o, list) else one(o)

    return walk(stored)


# ---- the declaration --------------------------------------------------------------------------------------------
def _model_entry(model):
    """MODELS[model]; raises _Unusable with the models that are planted for any other value."""
    if model not in MODELS:
        raise _Unusable(
            f"model {model!r}; this version plants: "
            + "; ".join(f"{k}: {m['equation']}" for k, m in MODELS.items())
        )
    return MODELS[model]


def template(model):
    """The declaration of `model` ('decay', 'recovery' or 'adc') as a dict to fill in and save as JSON.
    Every value written as <...> must be replaced; keys that start with an underscore are notes and are ignored.
    Returns the dict; raises ValueError for another model."""
    M = _model_entry(model)
    pname, punits = M["protocol"]

    def units(table):
        return ", ".join(table) + ", or a number: the size of one unit in " + next(iter(table))

    d = {"model": model, "_equation": M["equation"]}
    if model != "adc":
        d["estimate"] = "<time: the result is T; rate: the result is 1 / T>"
    if model == "recovery":
        d["b_over_a"] = (
            "<b / a of the signal equation that the fit assumes: 2 for a perfect inversion, 1 for saturation recovery>"
        )
    runit = (
        " | ".join(f"{e}: {units(t)}" for e, (t, _) in M["estimates"].items())
        if model != "adc"
        else units(_DIFF)
    )
    d.update(
        {
            "entrypoint": "<the documented command with {inputs} and {out}, as for finish_check.py --rerun>",
            "inputs": "<the real input folder, as for finish_check.py --inputs>",
            "signal": {
                "file": "<file in the input folder that holds the measured signal (.npy, .npz, NIfTI)>",
                "key": "<name of the array in an .npz file, else null>",
                "axis": "<index of the contrast axis of that array, an integer>",
                "kind": "<magnitude, signed or complex>",
            },
            "protocol": {
                "file": f'<file in the input folder that holds the {pname} (.json, .npy, .npz); null if "values" is given>',
                "key": "<key in that file (a/b for nested JSON), else null>",
                "values": None,
                "_values": 'a list here (and "file": null) declares the values inline; the protocol dependence is then not checked',
                "unit": f"<{units(punits)}>",
            },
            "result": {
                "file": "<file that the entrypoint writes into {out}>",
                "key": "<name of the array in an .npz file, else null>",
                "unit": f"<{runit}>",
                "delivered": "<path of the delivered result file; null: the entrypoint is run once on the unchanged inputs>",
            },
            "noise_sigma": "<SD of ONE real component of the noise in the unit of the signal array; null plants no noise>",
            "tol_rel": "<relative error of the result that the study accepts, a number above 0 and below 0.5; there is no default>",
        }
    )
    return d


def _config(decl):
    """Checked declaration as a namespace; raises _Unusable with the reason."""
    if not isinstance(decl, dict):
        raise _Unusable("the declaration is not a JSON object")
    d = {k: v for k, v in decl.items() if not str(k).startswith("_")}
    M = _model_entry(d.get("model"))
    for name, allowed in _KEYS.items():
        part = d if not name else d.get(name)
        if not isinstance(part, dict):
            raise _Unusable(f'"{name}" must be an object with the keys {list(allowed)}')
        part = {k: v for k, v in part.items() if not str(k).startswith("_")}
        if name:
            d[name] = part
        extra = sorted(k for k in part if k not in allowed)
        if extra:
            raise _Unusable(
                f"unknown key {extra} in {name or 'the declaration'}; the keys are {list(allowed)}"
            )
        for k, v in part.items():
            if isinstance(v, str) and v.strip().startswith("<"):
                raise _Unusable(f"fill in {name + '.' if name else ''}{k}: {v}")

    def num(v):
        return isinstance(v, (int, float)) and not isinstance(v, bool) and np.isfinite(v)

    def text(v):
        return isinstance(v, str) and v.strip() != ""

    def unit(u, table, where):
        if num(u) and u > 0:
            return float(u)
        if isinstance(u, str) and u in table:
            return table[u]
        raise _Unusable(
            f"{where}: unit {u!r}; use one of {list(table)} or a number, the size of one unit in {next(iter(table))}"
        )

    c = SimpleNamespace(model=d["model"], M=M)
    c.tol = d.get("tol_rel")
    if not num(c.tol) or not 0 < c.tol < 0.5:
        raise _Unusable(
            "tol_rel is required and has no default: the relative error of the result that the study accepts, "
            "a number above 0 and below 0.5"
        )
    c.sigma = d.get("noise_sigma", "")
    if c.sigma is not None and not (num(c.sigma) and c.sigma >= 0):
        raise _Unusable(
            "noise_sigma: the SD of ONE real component of the noise in signal units, or null for a plant without noise"
        )
    c.sigma = float(c.sigma or 0.0)
    c.estimate = d.get("estimate", "diffusivity" if c.model == "adc" else None)
    if c.estimate not in M["estimates"]:
        raise _Unusable(
            f"estimate {c.estimate!r}; the model {c.model} takes {list(M['estimates'])}"
        )
    c.b_over_a = d.get("b_over_a")
    if c.model == "recovery":
        if not num(c.b_over_a) or c.b_over_a <= 0:
            raise _Unusable(
                "b_over_a is required for the model recovery: b / a of S = a - b exp(-t / T1) "
                "(2: perfect inversion, 1: saturation recovery)"
            )
    elif c.b_over_a is not None:
        raise _Unusable(f"b_over_a belongs to the model recovery, not to {c.model}")
    c.entry = d.get("entrypoint")
    if not text(c.entry) or "{inputs}" not in c.entry or "{out}" not in c.entry:
        raise _Unusable("entrypoint: the documented command with {inputs} and {out}")
    c.inputs = d.get("inputs")
    if not text(c.inputs):
        raise _Unusable("inputs: the real input folder")
    s, p, r = d["signal"], d["protocol"], d["result"]
    if not text(s.get("file")) or not text(r.get("file")):
        raise _Unusable("signal.file and result.file are required")
    c.sig_file, c.sig_key, c.axis, c.kind = s["file"], s.get("key"), s.get("axis"), s.get("kind")
    if not isinstance(c.axis, int) or isinstance(c.axis, bool):
        raise _Unusable(
            "signal.axis: the index of the contrast axis of the signal array, an integer"
        )
    if c.kind not in _KINDS:
        raise _Unusable(f"signal.kind {c.kind!r}; one of {list(_KINDS)}")
    c.res_file, c.res_key, c.delivered = r["file"], r.get("key"), r.get("delivered")
    c.res_unit_name = r.get("unit")
    c.res_unit = unit(c.res_unit_name, M["estimates"][c.estimate][0], "result")
    c.power = M["estimates"][c.estimate][1]
    c.prot_unit_name = p.get("unit")
    c.prot_unit = unit(c.prot_unit_name, M["protocol"][1], "protocol")
    c.prot_file, c.prot_key, c.prot_values = p.get("file"), p.get("key"), p.get("values")
    if (c.prot_file is None) == (c.prot_values is None):
        raise _Unusable(
            'protocol: give either "file" (with "key") or "values", not both and not neither'
        )
    if c.prot_values is not None and not (
        isinstance(c.prot_values, list) and all(num(v) for v in c.prot_values)
    ):
        raise _Unusable("protocol.values: a list of numbers")
    return c


# ---- running the entrypoint -------------------------------------------------------------------------------------
def _copy_local_modules(script, dst, seen):
    """Copy the local modules that a Python script imports (and theirs) next to its copy."""
    try:
        tree = ast.parse(Path(script).read_text())
    except (SyntaxError, UnicodeDecodeError, OSError):
        return
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            mods.add(node.module.split(".")[0])
    for mod in sorted(mods - seen):
        seen.add(mod)
        src = Path(script).parent / f"{mod}.py"
        pkg = Path(script).parent / mod
        if src.is_file():
            shutil.copy2(src, dst / src.name)
            _copy_local_modules(src, dst, seen)
        elif (pkg / "__init__.py").is_file() and not (dst / mod).exists():
            shutil.copytree(pkg, dst / mod)


def _run_entry(cfg, root, python, inputs_dir, work, timeout):
    """Run the entrypoint in `work` on `inputs_dir`; returns (exit status or None, last output lines, out folder)."""
    tokens = shlex.split(cfg.entry)
    scripts = {t: root / t for t in tokens if t.endswith(_SCRIPTS) and (root / t).is_file()}
    if not scripts:
        raise _Unusable(f"entrypoint: no script named in the command exists under {root}")
    for t, src in scripts.items():
        shutil.copy2(src, work / Path(t).name)
        if t.endswith(".py"):
            _copy_local_modules(src, work, {Path(t).stem})
    out = work / "out"
    parts = [
        str(work / Path(t).name)
        if t in scripts
        else t.replace("{inputs}", str(inputs_dir)).replace("{out}", str(out))
        for t in tokens
    ]
    if parts[0] in ("python", "python3"):
        parts[0] = python
    try:
        r = subprocess.run(parts, cwd=work, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, f"no end after {timeout:.0f} s", out
    except OSError as e:
        return None, str(e), out
    return r.returncode, " | ".join((r.stderr or r.stdout).strip().splitlines()[-2:])[:300], out


def _region_stats(est, labels, values, w, tol, power, noisy):
    """Per region: q = median estimate / planted (weights w), its relative SE, the share c of w that has an
    estimate (not 0, not NaN), and whether the region is off: outside tol_rel whatever the noise (3 SE) and the
    voxels without estimate hold. The median is taken over u = 1 / estimate for a time (power 1) and over the
    estimate for a rate or diffusivity (power -1); the rules are derived in the docstring of run_check."""
    q, se, share, off = [], [], [], []
    for r, v in enumerate(values, 1):
        sel = labels == r
        x, ww = est[sel], w[sel]
        total = ww.sum()
        ok = np.isfinite(x) & (x != 0) & (ww > 0)
        x, ww = x[ok], ww[ok]
        c = ww.sum() / total if total > 0 else 0.0
        share.append(c)
        if x.size == 0:
            q.append(np.nan)
            se.append(np.inf)
            off.append(False)
            continue
        u = 1.0 / x if power > 0 else x
        m = float(_wpercentile(u, ww, 50))
        n_eff = ww.sum() ** 2 / (ww**2).sum()
        s = (
            0.0
            if not noisy
            else 1.2533 * 1.4826 * float(_wpercentile(np.abs(u - m), ww, 50)) / np.sqrt(n_eff)
            if n_eff >= _N_SE
            else np.inf
        )
        # the median over all voxels of the region lies between these quantiles of the estimated ones (c > 1/2)
        lo, hi = (
            _wpercentile(u, ww, (100 * max(0.0, 1 - 0.5 / c), 100 * min(1.0, 0.5 / c)))
            if noisy
            else (m, m)
        )
        # tol_rel around the planted value, in u
        band = sorted((v * (1 + k * tol)) ** -power for k in (-1, 1))
        off.append(
            bool(
                (c > 0.5 or not noisy)
                and (hi + _Z_FAIL * s < band[0] or lo - _Z_FAIL * s > band[1])
            )
        )
        q.append(m**-power / v if m != 0 else np.inf)
        se.append(s / abs(m) if m != 0 else np.inf)
    return np.array(q), np.array(se), np.array(share), np.array(off)


def _pct(a):
    return " / ".join("none" if not np.isfinite(v) else f"{100 * v:+.1f}" for v in a) + " %"


def _num(a, digits=4):
    return " / ".join(f"{v:.{digits}g}" for v in np.atleast_1d(a))


def run_check(declaration, root=".", python=None, timeout=1800.0, keep=False, strict=False):
    """Run the recovery check of one declaration. Returns (exit status, lines); the last line is the verdict.
    declaration: dict as printed by template() and filled in. root: folder that the paths of the declaration are
    relative to. python: interpreter that replaces a leading `python` of the entrypoint (default:
    root/.venv/bin/python if it exists, else this interpreter). timeout: seconds allowed per run of the
    entrypoint. keep: keep the run folders and print where they are. strict: status 2 instead of 0 when nothing
    could be compared. Raises ValueError for a declaration that cannot be used (the command line exits 2).
    Exit status 0 with a last line `RECOVERY PASS ...`: at least one PASS and no FAIL. Status 1, `RECOVERY FAIL
    ...`: a FAIL. Status 0 (strict: 2) with a last line that starts with `NOT CHECKED`: the declaration is usable
    but no comparison ended in PASS or FAIL (the result is on another grid than the signal, the entrypoint stops
    on the planted copy while it runs on an unchanged one, the protocol cannot measure the planted values, the
    signal grid has no or more than three axes or too few voxels, only WARN lines); the reason is the line
    `NOT CHECKED recovery: ...`, and no line starts with PASS or FAIL. A delivery is not failed for what this
    script cannot compare.

    The entrypoint is run two times (plant A, plant B), once more if result.delivered is null, once more without
    noise if the bias fails (to tell a noise bias from a model or scale error), once more if plant B stops.

    Decision rules, with q = median estimate / planted value of a region:
    - voxels that count: weight min(1, E / E10), with E the signal energy of the voxel (mean squared signal less
      the part of the declared noise) and E10 the level under which 10 % of the total energy lies; weight 0 where
      the delivered result is 0 or NaN. Background and voxels that the delivery leaves out enter no median.
    - planted values: the 10th / 50th / 90th percentile of the delivered result (10 / 37 / 63 / 90 for the four
      regions of a volume), at least 2 tol_rel apart, so that a region that receives its neighbour's value is
      outside the tolerance; a flat delivered result is spread by that step around its median.
    - median: over the estimate for a rate or a diffusivity, over 1 / estimate for a time. A fit that is unbiased
      in the rate returns negative times in a share of the voxels of a slow decay; as rates they lie on the slow
      side, as times they would count as fast and pull the median down (3 % at a rate SD of half the rate, 18 %
      at 0.8 of it).
    - bias: PASS if |q - 1| <= tol_rel in every region. FAIL only if a region is outside tol_rel by more than
      3 SE, with SE = 1.2533 x 1.4826 MAD / sqrt(n) the standard error of a median (a region under 8 voxels has
      no SE); 3 SE in up to eight comparisons leaves about 1 % chance of a FAIL by noise alone. Where the
      entrypoint gives an estimate on the planted copy for only a share c of a region, the median over all its
      voxels lies between the quantiles 1 - 1/(2c) and 1/(2c) of the estimated ones, and that whole interval
      must be outside (c <= 1/2: no FAIL is possible, WARN coverage). In between: WARN.
    - orientation: for every axis permutation and flip, the share of planted voxels whose rank class (voxels
      sorted by estimate, classes sized like the regions) equals the planted label. PASS if the delivered
      orientation beats every other by 4 binomial SE, FAIL if another one beats it by 4 SE (47 alternatives in
      3-D: under 0.2 % by chance), else WARN. Ranks do not change with a unit, a scale or a monotonic bias.
    - factor: FAIL "unit" if the common q is within a factor 2 of 1000 or 1000000 (or their inverse); FAIL
      "scale" if q is the same in all regions within tol_rel, off by more than tol_rel, also without noise.
    - protocol dependence: plant B scales the result by s = max(1.25, 1 + 2.5 tol_rel) or 1 / s, towards the
      side where the delivered result has more room. PASS if est B / est A is within tol_rel of s in every
      region; FAIL if it is nearer 1 than s in every region; else WARN (a bound, grid or prior may limit it).
    - if the protocol cannot measure the delivered values (Cramer-Rao bound of a region median above
      tol_rel / 3): values 1000 or 1000000 times larger or smaller are planted if it can measure those (this
      tests the unit); else, if only the noise is the limit, WARN resolution; else values at the scale of the
      protocol (the geometric mean of its positive values) are planted; else nothing is compared (exit 2)."""
    cfg = _config(declaration)
    root = Path(root).resolve()
    lines = []
    base = Path(tempfile.mkdtemp(prefix="recover_check_"))
    try:
        status = _check(cfg, root, python, float(timeout), keep, base, lines)
    except _NotCompared as e:
        status = _not_compared(lines, *e.args)
    finally:
        if keep:
            lines.insert(max(len(lines) - 1, 0), f"KEPT the run folders: {base}")
        else:
            shutil.rmtree(base, ignore_errors=True)
    return (0 if status == 2 and not strict else status), lines


def _check(cfg, root, python, timeout, keep, base, lines):
    M = cfg.M
    tol = cfg.tol
    noisy = cfg.sigma > 0
    python = python or next(
        (
            str(c.absolute())
            for c in (root / ".venv/bin/python", root / ".venv/Scripts/python.exe")
            if c.exists()
        ),
        sys.executable,
    )
    real = root / cfg.inputs
    if not real.exists():
        raise _Unusable(f"inputs: {real} does not exist")

    def in_name(rel):
        return rel if real.is_dir() else real.name

    if not real.is_dir() and Path(cfg.sig_file).name != real.name:
        raise _Unusable(f"inputs is the file {real.name}; signal.file must be that file")
    sig_path = real / cfg.sig_file if real.is_dir() else real
    if sig_path.name.lower().endswith(".json"):
        raise _Unusable("signal.file: the signal array must be a .npy, .npz or NIfTI file")
    sig = np.asanyarray(_load(sig_path, cfg.sig_key, "signal"))
    if sig.dtype.kind not in "iufc":
        raise _Unusable(f"signal: the array has the type {sig.dtype}")
    if (cfg.kind == "complex") != np.iscomplexobj(sig):
        raise _Unusable(f"signal.kind is {cfg.kind} but the array has the type {sig.dtype}")
    if cfg.kind == "signed" and sig.dtype.kind == "u":
        raise _Unusable(f"signal.kind is signed but the array has the unsigned type {sig.dtype}")
    if not -sig.ndim <= cfg.axis < sig.ndim:
        raise _Unusable(f"signal.axis {cfg.axis}: the array has the shape {sig.shape}")
    if cfg.prot_file is not None:
        if real.is_dir() and not (real / cfg.prot_file).resolve().is_relative_to(real.resolve()):
            raise _Unusable(
                'protocol.file must lie in the input folder; declare other values inline as "values"'
            )
        stored = _load(real / cfg.prot_file if real.is_dir() else real, cfg.prot_key, "protocol")
    else:
        stored = cfg.prot_values
    try:
        x_file = np.asarray(stored, float).ravel()
    except (TypeError, ValueError):
        raise _Unusable("protocol: the declared entry is not a list of numbers")
    x = x_file * cfg.prot_unit
    nx = sig.shape[cfg.axis]
    need = 3 if cfg.model == "recovery" else 2
    if x.size != nx or len(np.unique(x)) < need or not np.all(np.isfinite(x)):
        raise _Unusable(
            f"protocol: {x.size} values ({len(np.unique(x))} distinct) for the {nx} samples of axis {cfg.axis} of the signal "
            f"{sig.shape}; the model {cfg.model} needs one value per sample and at least {need} distinct ones"
        )
    moved = np.moveaxis(sig, cfg.axis, -1)
    # signal energy per voxel: mean squared signal over the samples, less what the declared noise adds to it
    energy = (
        np.nan_to_num(np.abs(moved).astype(float) ** 2, posinf=0.0).mean(-1)
        - (1.0 if cfg.kind == "signed" else 2.0) * cfg.sigma**2
    )
    energy = np.squeeze(np.clip(energy, 0.0, None))
    grid = energy.shape
    nd = energy.ndim
    if nd not in (1, 2, 3):
        raise _NotCompared(
            f"the signal {sig.shape} has {nd} axes besides the contrast axis (singleton axes not counted); 1 to 3 can be "
            "planted",
            f"a signal grid with {nd} axes",
        )
    if not (energy > 0).any():
        raise _Unusable("signal: no voxel holds signal above the declared noise_sigma")
    # how much a voxel counts: fully from the energy level under which 10 % of the total signal energy lies, in proportion below
    count = np.minimum(1.0, energy / _wpercentile(energy[energy > 0], energy[energy > 0], 10))
    rng = np.random.default_rng(0)

    def run(tag, new_signal=None, new_protocol=None):
        """Entrypoint on a copy of the inputs with the given replacements; returns (result in base units or None, why not)."""
        work = base / tag
        work.mkdir()
        inp = work / "inputs"
        if real.is_dir():
            shutil.copytree(real, inp)
        else:
            inp.mkdir()
            shutil.copy2(real, inp / real.name)
        changes = {}
        if new_signal is not None:
            changes.setdefault(inp / in_name(cfg.sig_file), {})[cfg.sig_key] = new_signal
        if new_protocol is not None:
            changes.setdefault(inp / in_name(cfg.prot_file), {})[cfg.prot_key] = new_protocol
        for path, ch in changes.items():
            _patch(path, ch)
        code, tail, out = _run_entry(cfg, root, python, inp, work, timeout)
        res = (None, f"it exited {code}: {tail}" if code is not None else tail)
        if code == 0:
            hits = [h for h in (out / cfg.res_file, work / cfg.res_file) if h.is_file()] or [
                h
                for h in sorted(work.rglob(Path(cfg.res_file).name))
                if inp not in h.parents and h.is_file()
            ]
            if not hits:
                res = (None, f"it ended without writing {cfg.res_file} into {{out}}")
            else:
                try:
                    res = (_load_result(cfg, hits[0], "result"), "")
                except (TypeError, ValueError) as e:
                    res = (None, f"its result cannot be read: {e}")
        if not keep:
            shutil.rmtree(work, ignore_errors=True)
        return res

    # the operating point: the delivered result
    unchanged = None
    if cfg.delivered is not None:
        try:
            deliv = _load_result(cfg, root / cfg.delivered, "result.delivered")
        except _Unusable:  # _load names the reason
            raise
        except (TypeError, ValueError):
            raise _Unusable("result.delivered: the entry is not an array of numbers")
        deliv_name = cfg.delivered
    else:
        unchanged = run("unchanged")
        if unchanged[0] is None:
            lines.append(_entry_fails(unchanged[1]))
            lines.append(
                "RECOVERY FAIL (1): the entrypoint has to run on a copy of its inputs before a truth can be planted."
            )
            return 1
        deliv, deliv_name = unchanged[0], "the result of the entrypoint on the unchanged inputs"
    on_grid = deliv.shape == grid
    if on_grid:
        pos = np.isfinite(deliv) & (deliv > 0) & (energy > 0)
        vals, w = deliv[pos], energy[pos]
        # ... and only where the delivered result has a value
        count = np.where(np.isfinite(deliv) & (deliv != 0), count, 0.0)
    else:
        vals = deliv[np.isfinite(deliv) & (deliv > 0)]
        w = np.ones(vals.size)
    if vals.size == 0:
        raise _Unusable(
            f"{deliv_name} holds no positive finite value where the signal is above the noise: there is no operating point to plant "
            "(check result.delivered, result.key and noise_sigma)"
        )
    k_regions = _n_regions(nd)
    values = _wpercentile(vals, w, _PCT[k_regions])
    top = values[-1]
    lo, hi = _wpercentile(vals, w, (5, 95))
    for k in range(1, k_regions):
        values[k] = max(values[k], values[k - 1] * (1 + _STEP * tol))
    values /= np.sqrt(values[-1] / top)  # a spread flat map stays centred on its values
    try:
        labels = planted_regions(count)
    except _Unusable as e:
        raise _NotCompared(
            f"{e}; a voxel counts where the signal is above the noise and {deliv_name} has a value",
            "too few voxels to plant in",
        )
    in_reg = [labels == r for r in range(1, k_regions + 1)]
    # voxels that count, per region
    n_eff = [count[m].sum() ** 2 / max((count[m] ** 2).sum(), 1e-300) for m in in_reg]
    # their mean RMS amplitude
    a_reg = [(count[m] * np.sqrt(energy[m])).sum() / max(count[m].sum(), 1e-300) for m in in_reg]
    a_ref = float((count * np.sqrt(energy)).sum() / count.sum())
    n_all = count.sum() ** 2 / (count**2).sum()
    floor = (
        (1 / np.sqrt(12))
        if np.issubdtype(sig.dtype, np.integer)
        else a_ref * float(np.finfo(sig.dtype).eps)
    )

    def predicted(vals_, sigma):
        return max(_predicted_se(cfg, x, v, a, sigma, n) for v, a, n in zip(vals_, a_reg, n_eff))

    moved_point = ""
    sigma_eff = max(cfg.sigma, floor)
    se0 = predicted(values, sigma_eff)
    extra = []
    declared_values = values.copy()
    if _Z_FAIL * se0 > tol:
        better = sorted(
            (predicted(values * 1000.0**k, sigma_eff), abs(k), k) for k in (1, -1, 2, -2)
        )
        x_pos = x[x > 0]
        centre = float(np.exp(np.mean(np.log(x_pos)))) ** cfg.power if x_pos.size else np.nan
        ladder = centre * (1 + _STEP * tol) ** (np.arange(k_regions) - (k_regions - 1) / 2)
        if _Z_FAIL * better[0][0] <= tol:
            values = values * 1000.0 ** better[0][2]
            moved_point = "values 1000 or 1000000 times away that the protocol can measure"
        elif _Z_FAIL * predicted(values, floor) <= tol:
            extra.append(
                f"WARN resolution: at noise_sigma {cfg.sigma:g} the Cramer-Rao bound of a region median is {100 * se0:.3g} % "
                f"(3 SE = {300 * se0:.3g} %, tol_rel {100 * tol:g} %): a bias of tol_rel cannot be told from noise here"
            )
        elif np.isfinite(centre) and _Z_FAIL * predicted(ladder, sigma_eff) <= tol:
            values = ladder
            moved_point = f"values at the scale of the {M['protocol'][0]}"
        else:
            return _not_compared(
                lines,
                f"with this protocol and noise the planted signal does not determine the values of {deliv_name} "
                f"({_num(values / cfg.res_unit)} {cfg.res_unit_name}; Cramer-Rao bound of a region median {100 * se0:.3g} %), "
                "nor values at the scale of the protocol: check the declared units, the protocol entry and noise_sigma",
                "the protocol cannot measure the planted values",
            )
    with np.errstate(all="ignore"):
        unit = _unit_signal(cfg, x, values)  # (regions, samples), unit amplitude
        clean = np.nan_to_num(
            (np.sqrt(energy) / np.sqrt((unit**2).mean(-1))[labels - 1])[..., None]
            * unit[labels - 1]
        )
    missing_zero = np.squeeze(np.all(moved == 0, axis=-1))
    missing_nan = (
        np.squeeze(np.all(np.isnan(moved), axis=-1))
        if sig.dtype.kind in "fc"
        else np.zeros(grid, bool)
    )

    def plant(with_noise):
        s = clean.astype(complex if cfg.kind != "signed" else float)
        if with_noise:
            g = np.random.default_rng(1)
            s = (
                s
                + cfg.sigma * g.normal(size=s.shape)
                + (1j * cfg.sigma * g.normal(size=s.shape) if cfg.kind != "signed" else 0)
            )
        s = np.abs(s) if cfg.kind == "magnitude" else s
        s[missing_zero] = 0
        if missing_nan.any():
            s[missing_nan] = np.nan
        return _cast(np.moveaxis(s.reshape(moved.shape), -1, cfg.axis), sig)

    def ru(v):
        return f"{_num(np.asarray(v) / cfg.res_unit)} {cfg.res_unit_name}"

    src = (
        f"{cfg.prot_file}{':' + str(cfg.prot_key) if cfg.prot_key else ''}"
        if cfg.prot_file
        else "the declaration"
    )
    snr = (
        f"noise SD {cfg.sigma:g} (RMS signal / noise SD = {a_ref / cfg.sigma:.3g})"
        if noisy
        else "no noise"
    )
    lines.append(
        f"READ {cfg.sig_file}{'[' + str(cfg.sig_key) + ']' if cfg.sig_key else ''} {sig.shape} {sig.dtype}, {nx} {M['protocol'][0]} "
        f"from {src} ({_num(x_file.min())} to {_num(x_file.max())} {cfg.prot_unit_name}); {deliv_name}: "
        f"{' / '.join(f'{v}th' for v in _PCT[k_regions])} percentile"
        f"{' (weighted by signal energy)' if on_grid else ' (unweighted: its shape ' + str(deliv.shape) + ' is not the signal grid ' + str(grid) + ')'}"
        f" = {ru(declared_values)}. PLANTED {k_regions} regions of {' / '.join(f'{v:.0f}' for v in n_eff)} voxels that count (signal above the noise{' and a delivered value' if on_grid else ''}): {ru(values)}"
        f"{' (' + moved_point + ', not the delivered ones: see the factor line)' if moved_point else ''} through "
        f"{M['equation']}; every voxel keeps the RMS amplitude of the real signal (mean {a_ref:.4g}), {snr}, {cfg.kind} data."
    )
    lines.extend(extra)
    not_planted = (
        f"NOT CHECKED what the planted signal does not hold: {M['not_planted']}, noise that varies over the image, "
        f"values outside {ru([values[0], values[-1]])}"
    )

    def close(n_fail, short="only WARN lines"):
        lines.append(not_planted)
        n_pass = sum(l.startswith("PASS") for l in lines)
        n_warn = sum(l.startswith("WARN") for l in lines)
        limit = "This proves the entrypoint on the planted case at the operating point, not the result on the real data."
        if n_fail:
            lines.append(
                f"RECOVERY FAIL ({n_fail}): fix the entrypoint, not the declaration, and run the check again. {limit}"
            )
            return 1
        if not n_pass:
            return _not_compared(
                lines, "no comparison ended in PASS or FAIL; the lines above say why", short
            )
        lines.append(f"RECOVERY PASS ({n_pass} PASS, {n_warn} WARN). {limit}")
        return 0

    # plant A: the real protocol
    signal_a = plant(noisy)
    est, why = run("plant_a", signal_a)
    if est is None:
        unchanged = unchanged or run("unchanged")
        if unchanged[0] is None:
            lines.append(_entry_fails(unchanged[1]))
            return close(1)
        return _not_compared(
            lines,
            f"the entrypoint runs on an unchanged copy of the inputs, but on the copy with the planted signal {why}",
            "the entrypoint stops on the planted copy",
        )
    if deliv.shape == est.shape and np.array_equal(est, deliv, equal_nan=True):
        lines.append(
            f"FAIL planted signal not used: the result on the planted copy is identical to {deliv_name}: the result does not "
            f"depend on {cfg.sig_file} in {{inputs}} (the entrypoint reads the signal from another place, or writes a result that "
            "does not come from it)"
        )
        return close(1)
    cands = [g for g in _transforms(nd) if tuple(grid[p] for p in g[0]) == est.shape]
    if not cands:
        return _not_compared(
            lines,
            f"the result has the shape {est.shape}, the signal grid {grid}: the planted regions cannot be compared "
            "voxel by voxel",
            "the result is on another grid than the signal",
        )
    n_fail = 0
    placed = "of the planted voxels that count"
    g_identity = _transforms(nd)[0]
    acc = sorted(
        (
            (a, g == g_identity, g)
            for a, g in zip(_placements(est, labels, count, cands, rng, cfg.power), cands)
        ),
        key=lambda t: (-t[0], not t[1]),
    )
    ident = next((a for a in acc if a[1]), None)
    other = next((a for a in acc if not a[1]), None)

    def binom(p, q):
        return np.sqrt((p * (1 - p) + q * (1 - q)) / n_all)

    g_use = g_identity
    resolved = True
    if ident is None:
        n_fail += 1
        g_use = acc[0][2]
        clear = len(acc) == 1 or acc[0][0] - acc[1][0] > _Z_PLACE * binom(acc[0][0], acc[1][0])
        lines.append(
            f"FAIL orientation: the result has the shape {est.shape}, the signal grid {grid}: its axes are reordered"
            + (
                f" ({_name(g_use)} puts {100 * acc[0][0]:.0f} % {placed} in their region)"
                if clear
                else ""
            )
        )
    elif other is None or ident[0] - other[0] > _Z_PLACE * binom(ident[0], other[0]):
        lines.append(
            f"PASS orientation: {100 * ident[0]:.0f} % {placed} come back in their region"
            + (f"; next best: {100 * other[0]:.0f} % after {_name(other[2])}" if other else "")
        )
    elif other[0] - ident[0] > _Z_PLACE * binom(ident[0], other[0]):
        n_fail += 1
        g_use = other[2]
        lines.append(
            f"FAIL orientation: the planted regions come back after {_name(g_use)}: {100 * other[0]:.0f} % {placed} in their region, "
            f"{100 * ident[0]:.0f} % as delivered: the axes of the result array are not those of the signal array"
        )
    else:
        resolved = False
        lines.append(
            f"WARN orientation not resolved: {100 * ident[0]:.0f} % {placed} come back in their region as delivered, "
            f"{100 * other[0]:.0f} % after {_name(other[2])}: too few voxels or too much scatter to tell the two apart"
        )
    est_a = _undo(est, g_use)
    after = "" if g_use == g_identity else f" (after undoing {_name(g_use)})"
    q, se, share, off = _region_stats(est_a, labels, values, count, tol, cfg.power, noisy)
    if np.isnan(q).all():
        lines.append(
            "NOT CHECKED factor and bias: on the planted copy the entrypoint gave no estimate (0 or NaN) in any voxel that counts"
        )
        return close(n_fail, "no estimate on the planted copy")
    covered = f"{_pct(share).replace('+', '')} of the planted voxels that count"
    if share.min() <= 0.5:
        lines.append(
            f"WARN coverage: on the planted copy the entrypoint gave an estimate (not 0, not NaN) for {covered}, per region; "
            "where it is half or less, the voxels left out can hold any value and the bias line cannot fail"
        )
    seen = np.isfinite(q) & (q > 0)
    c = float(np.median(q[seen])) if seen.any() else 1.0
    k = int(round(np.log10(c) / 3))
    unit_off = k in (-2, -1, 1, 2) and abs(np.log10(c) - 3 * k) <= np.log10(2.0)
    v_cmp = values * 1000.0**k if unit_off else values
    qc = q
    if unit_off:
        qc, se, _, off = _region_stats(est_a, labels, v_cmp, count, tol, cfg.power, noisy)

    def states(ratio, far):
        return np.where(
            np.isnan(ratio),
            "none",
            np.where(np.abs(ratio - 1) <= tol, "ok", np.where(far, "off", "open")),
        )

    st = states(qc, off)
    cause = ""
    q0 = None
    if "off" in st:
        if noisy:
            est0, _ = run("plant_a_no_noise", plant(False))
            if est0 is not None and est0.shape == est.shape:
                q0, _, _, off0 = _region_stats(
                    _undo(est0, g_use), labels, v_cmp, count, tol, cfg.power, False
                )
        if q0 is not None and "off" not in states(q0, off0):
            cause = "noise"
        else:
            ref = q0 if q0 is not None else qc
            ref = ref[np.isfinite(ref)]
            cause = (
                "scale"
                if ref.size and ref.min() > 0 and ref.max() / ref.min() - 1 <= tol
                else "value"
            )
    if unit_off:
        n_fail += 1
        back = (
            f"; a signal planted with {ru(values)} comes back as {ru(values * q)}"
            if moved_point
            else ""
        )
        lines.append(
            f"FAIL factor{after}: estimate / planted = {_num(q)} per region, a power of 1000: the result is not in the declared "
            f"unit {cfg.res_unit_name!r}, or the entrypoint takes the protocol values in another unit than the declared "
            f"{cfg.prot_unit_name!r}{back}"
        )
    elif cause == "scale":
        n_fail += 1
        ref = q0 if q0 is not None else qc
        lines.append(
            f"FAIL factor{after}: estimate / planted = {_num(ref)} per region{' without noise' if q0 is not None else ''}, the same "
            f"factor {float(np.nanmedian(ref)):.4g} everywhere: a scale (a conversion constant, a protocol value taken in another "
            "unit or held fixed in the code, a wrong model constant)"
        )
    else:
        lines.append(
            f"PASS factor{after}: estimate / planted = {_num(q)} per region: no power of 1000 and no common scale factor"
        )
        if moved_point:
            lines.append(
                f"WARN operating point: the values of {deliv_name} ({ru(declared_values)}) cannot be measured with this protocol, "
                f"while the entrypoint returns {ru(values * q)} for a signal planted with {ru(values)}: the delivered file is not "
                "what this entrypoint computes from such a signal, or the declared units of protocol and result do not belong together"
            )
    head = f"bias at the operating point{after}{' (after removing the factor 1000^' + str(k) + ')' if unit_off else ''}"
    detail = (
        f"median estimate / planted - 1 = {_pct(qc - 1)} per region (tol_rel {100 * tol:g} %"
        + (
            f"; 3 SE = {_pct(_Z_FAIL * np.where(np.isfinite(se), se, np.nan)).replace('+', '')}"
            if noisy
            else ""
        )
        + ")"
    )
    if cause == "scale" and not unit_off:
        lines.append(f"NOT CHECKED {head}: remove the common factor first ({detail})")
    elif cause == "noise":
        n_fail += 1
        lines.append(
            f"FAIL {head}: {detail}; the same plant without noise comes back within {_pct(q0 - 1)}: the bias comes from the noise "
            f"(RMS signal / noise SD = {a_ref / cfg.sigma:.3g}). "
            + (
                "Magnitude data near the noise floor bias a least-squares or log-linear fit: model the floor or leave out the "
                "samples near it"
                if cfg.kind == "magnitude"
                else "The fit is biased at this SNR"
            )
        )
    elif cause:
        n_fail += 1
        lines.append(
            f"FAIL {head}: {detail}"
            + (f"; without noise {_pct(q0 - 1)}" if q0 is not None else "")
            + (
                ": a further common factor"
                if cause == "scale"
                else ": the error differs between the regions and is there without "
                "noise: the signal model or the timing of the fit differs from "
                + M["equation"]
                + (
                    ""
                    if resolved
                    else ", or the result is shifted or resampled against the signal grid"
                )
            )
        )
    elif "open" in st:
        lines.append(
            f"WARN {head}: {detail}: above tol_rel in a region, but not by more than the noise (3 SE; none under {_N_SE} "
            "voxels)"
            + (
                f" and the voxels without an estimate ({covered} have one)"
                if share.min() < 0.9995
                else ""
            )
            + " can explain"
        )
    else:
        lines.append(f"PASS {head}: {detail}")

    # plant B: the same signal array, protocol values scaled in the copied file
    name = "protocol dependence"
    if cfg.prot_file is None:
        lines.append(
            f"NOT CHECKED {name}: the protocol values are declared inline, not in a file of the input folder that the "
            "entrypoint reads"
        )
        return close(n_fail)
    s_big = max(1.25, 1 + 2.5 * tol)
    m_a = q * values
    first = s_big if hi / declared_values[-1] >= declared_values[0] / lo else 1 / s_big
    for attempt, s in enumerate((first, 1 / first)):
        f = s ** (1.0 / cfg.power)  # protocol factor that scales the result by s at the same signal
        est_b, why_b = run(f"plant_b{attempt}", signal_a, _scaled_protocol(stored, f))
        if est_b is not None:
            break
    if est_b is None or est_b.shape != est.shape:
        lines.append(
            f"NOT CHECKED {name}: with the {M['protocol'][0]} of {src} multiplied by {f:.4g} (and by {1 / f:.4g}) "
            + (
                f"the entrypoint did not give a result: {why_b}"
                if est_b is None
                else f"the result has the shape {est_b.shape}"
            )
        )
        return close(n_fail)
    m_b = (
        _region_stats(_undo(est_b, g_use), labels, values, count, tol, cfg.power, False)[0] * values
    )
    both = np.isfinite(m_a) & np.isfinite(m_b) & (m_a != 0)
    r = m_b[both] / m_a[both]
    told = f"with the {M['protocol'][0]} of {src} multiplied by {f:.4g} and the same signal, the result changes by the factor {_num(r)} per region (expected {s:.4g})"
    if not both.any():
        lines.append(f"NOT CHECKED {name}: no region has an estimate in both plants")
    elif np.all(np.abs(r / s - 1) <= tol):
        lines.append(f"PASS {name}: {told}")
    elif np.all(np.abs(np.log(np.abs(r) + 1e-300)) < 0.5 * abs(np.log(s))):
        n_fail += 1
        same = " (identical arrays)" if np.array_equal(est_b, est, equal_nan=True) else ""
        lines.append(
            f"FAIL {name}: {told}{same}: the entrypoint does not take the {M['protocol'][0]} from {src} of the input folder "
            "(held fixed in the code, or read from another place than the declared one)"
        )
    else:
        lines.append(
            f"WARN {name}: {told}: neither unchanged nor as expected; a bound, a grid or a prior of the fit may limit the scaled "
            f"values ({ru(values * s)}), or a part of the protocol is held fixed"
        )
    return close(n_fail)


def main(argv=None):
    """Command line: `recover_check.py DECLARATION.json` or `recover_check.py --template MODEL`; returns the exit status.
    argv: list of arguments (default: sys.argv[1:]). Prints the lines of run_check, or the declaration to fill in.
    Status 2: the declaration cannot be used (one line `DECLARATION NOT USABLE: ...`), or --strict and nothing compared."""
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("declaration", nargs="?", help="the filled-in declaration (JSON)")
    ap.add_argument(
        "--template",
        metavar="MODEL",
        help="print the declaration of a model to fill in: " + ", ".join(MODELS),
    )
    ap.add_argument(
        "--root",
        default=".",
        help="folder that the paths of the declaration are relative to (default: the current folder)",
    )
    ap.add_argument(
        "--python",
        help='interpreter for a leading "python" of the entrypoint (default: ROOT/.venv/bin/python, else this one)',
    )
    ap.add_argument(
        "--timeout",
        type=float,
        default=1800.0,
        help="seconds allowed per run of the entrypoint (default 1800)",
    )
    ap.add_argument(
        "--keep", action="store_true", help="keep the run folders and print where they are"
    )
    ap.add_argument(
        "--strict",
        action="store_true",
        help="exit 2, not 0, when nothing could be compared (last line NOT CHECKED)",
    )
    a = ap.parse_args(argv)
    try:
        if a.template:
            print(json.dumps(template(a.template), indent=2))
            return 0
        if not a.declaration:
            ap.error("give a declaration file or --template MODEL")
        try:
            decl = json.loads(Path(a.declaration).read_text())
        except (OSError, ValueError) as e:
            raise _Unusable(f"cannot read {a.declaration} as JSON ({e})")
        status, lines = run_check(decl, a.root, a.python, a.timeout, a.keep, a.strict)
    except _Unusable as e:
        print(f"DECLARATION NOT USABLE: {e}")
        return 2
    print("\n".join(lines))
    return status


if __name__ == "__main__":
    sys.exit(main())
