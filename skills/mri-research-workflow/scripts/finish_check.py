#!/usr/bin/env python3
r"""Finish check: run it before you report a task as done.

  python finish_check.py --require fit.py summary.json signal.npy --brief request.md protocol.json \
      --json summary.json:slope,intercept --range signal.npy:5:9 \
      --rerun "python fit.py --input {inputs}/data.npy --outdir {out}" --inputs inputs \
      --check "python <end check of the unit> <its arguments>"

Fix every FAIL line in the delivery, never in this script, and run the check again. Last line (exit status):
  ALL PASS (<n> check commands, <m> unit-and-scale values; names compared with <k> request files) (0)
    no FAIL and no open item
  INCOMPLETE: <open items>: <what to add> (2)  the delivery was not found wrong, but the check could not vouch
    for the named part: complete the call, or report that part as not checked. Open items:
    ACCURACY NOT CHECKED (no --check passed), NAMES NOT COMPARED WITH THE REQUEST (no --brief),
    <k> FILE NAMES OF THE REQUEST NOT DELIVERED, ENTRIES OF <k> JSON FILES NOT COMPARED WITH THE REQUEST
    (a required JSON file without a --json item)
  FIX THE FAIL LINES (<n>) (1)
  NOTHING TO CHECK (2)

  --require NAME ...   every deliverable the task lists (for a kind of script: your actual files), all in ONE
    folder: the folder the task names, else the workspace root (--root, default .). FAIL: a missing name, a
    split over folders, a name in a subfolder (--nested-ok if the task names that path), a local module that a
    required script imports from another folder, no environment record when code is delivered.
  --brief FILE ...     EVERY file that came with the request: the statement and any specification or protocol
    file, each read as text. Not compared: <vol.npy> (a placeholder) and a name that is only ever the value
    of an option in a command (--out vol.npy; a NOTE lists them). Any other file name that is neither
    delivered nor among the inputs is an open item: deliver it, or pass
  --not-asked NAME ... for a name the request does not ask you to deliver (the last line repeats it).
  --rerun "CMD"        the documented command, run without a shell in a fresh folder outside the workspace
    (--keep-tmp keeps it). The folder holds the scripts CMD names, the local modules they import and a copy
    of --inputs. {out} is an empty folder in it. "python" is --python (default: .venv/bin/python of the
    workspace, else this interpreter).
  --inputs FOLDER      the data of the rerun, copied to {inputs}. FAIL above --max-input-gb (default 2).
  --inputs-alt FOLDER  a second rerun on other inputs with the same file names.
  --expect FILE ...    files the rerun must write (default: at least one file).
  --rtol X             every file the rerun writes is compared with the delivered file of that name. A
    difference is a WARN that states the numbers; with --rtol it is a FAIL above X.
  --json FILE:KEYS     for EVERY required JSON file: the entries the request names for it, as a comma list of
    keys (nested with /) taken from the request, not from the file. Each must exist; KEY=LOW..HIGH also
    requires a number in [LOW, HIGH] there (unit and scale, as --range). FILE: states that the request
    names no entries for the file (the last line repeats it).
  --range SPEC ...     FILE:LOW:HIGH, or FILE:ARRAY:LOW:HIGH for an .npz with several arrays: the median of the
    finite non-zero values of an NPY/NPZ/NIfTI file must lie in [LOW, HIGH], in the unit of the map. A test
    of unit and scale, not of accuracy.
  --check "CMD"        the end check of a unit, or a command of your own that compares the result with an
    expected value (closed form, simulated case with known parameters, independent estimate) and prints one
    PASS or FAIL line per comparison. It runs in the current folder. It fails on a FAIL line, a non-zero exit
    or no status line; NOT CHECKED lines alone: no FAIL, not counted. Repeatable.
  --timeout S          limit of each rerun and each check in seconds (default 1800).
"""

# The manual above (--help prints it; it is the whole manual) is held below 4,000 characters. Not in it:
# NAME=VALUE in front of the --rerun command is set in its environment (a NOTE line says so); the copy of --inputs
# also answers to the folder's own name; the difference that --rtol limits is |a-b|/max(|a|,|b|) for a number of a
# JSON file and max|a-b|/max|b| for an array; --json FILE without the colon is read as FILE:, and an entry name that
# holds / and is no path into the file is looked up as written at the top level; --range takes the magnitude of
# complex values; --check looks a bare NAME.py up in the scripts folders of the installed skills;
# every flag that takes several items may be repeated; arrays are read with numpy (nibabel for NIfTI) of this
# interpreter, else of --python (a FAIL line says so when neither has the module).
import argparse
import ast
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ENV_PATTERNS = (
    "environment*",
    "requirements*",
    "*freeze*",
    "env*.txt",
    "env*.json",
    "*versions*",
    "pyproject.toml",
    "uv.lock",
    "environment.yml",
)
SKIP_DIRS = {
    ".git",
    ".venv",
    "venv",
    "env",
    "__pycache__",
    "node_modules",
    ".agents",
    ".cache",
    ".julia",
}
# folders that never go into the fresh folder
COPY_SKIP = {
    ".git",
    ".agents",
    "__pycache__",
    ".cache",
    "node_modules",
    ".julia",
    ".ipynb_checkpoints",
    ".pytest_cache",
    ".mypy_cache",
    ".ruff_cache",
}
SCRIPT_SUFFIXES = (".py", ".jl", ".m", ".sh", ".R")
CODE_SUFFIXES = (".py", ".jl", ".R", ".m", ".sh", ".ipynb")
ARRAY_SUFFIXES = (".npy", ".npz", ".nii", ".nii.gz")  # what --range can read
BRIEF_NAME = re.compile(
    r"(?:[\w\-.]+/)*[\w\-.]*\w\.(?:py|jl|sh|ipynb|json|md|txt|csv|tsv|ya?ml|toml|npy|npz|nii|nii\.gz|mat|"
    r"h5|hdf5|seq|png|jpe?g|pdf|svg|gif|tiff?|html|tex|bib|docx|xlsx|zip|mp4|dcm|mrd)"
)
BRIEF_URL = re.compile(r"(?:[A-Za-z][\w+.\-]*://|\bwww\.)[^\s\"'`<>]+")
# What ends a name in a request: blanks, quotes (also the typographic ones), long dashes, and the marks of lists and
# key-value pairs in prose, JSON and YAML.
BRIEF_SPLIT = re.compile(
    r"[\s\"'`,;:=|()" + "".join(map(chr, (0x2018, 0x2019, 0x201C, 0x201D, 0x2013, 0x2014))) + "]+"
)
BRIEF_OPTION = re.compile(r"--?[A-Za-z][\w\-]*")  # --word, -w: what stands before an option value
STATUS = re.compile(r"(PASS|FAIL|WARN|NOT CHECKED)\b[ :]*(.*)")
# what a required JSON file without a --json item needs: said in its NOT CHECKED line and in the last line
ADD_ENTRIES = (
    "open the request again and add --json FILE:<every entry it names for FILE, comma-separated>"
)


def _no_fail(lines):
    return not any(l.startswith("FAIL") for l in lines)


def find_all(root, name):
    """Every path below root (depth <= 3, skipping tool folders) whose relative path ends with name."""
    root = Path(root)
    hits = []
    direct = root / name
    if direct.exists():
        hits.append(direct)
    for dirpath, dirnames, _ in os.walk(root):
        rel = Path(dirpath).relative_to(root)
        # sorted: the order of the hits, and with it the first hit, is that of the names, not of the file system
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS and not d.startswith("."))
        if len(rel.parts) >= 3:
            dirnames[:] = []
        cand = Path(dirpath) / name
        if Path(dirpath) != root and cand.exists():
            hits.append(cand)
    return hits


def check_location(root, required):
    """Return (ok, lines, folder) for the required names; ok only if all are in one folder."""
    lines = []
    folders = {}
    for name in required:
        hits = find_all(root, name)
        if not hits:
            lines.append(f"FAIL missing deliverable: {name}")
            continue
        parent = hits[0].parent.relative_to(root) if Path(name).parent == Path(".") else Path(".")
        folders.setdefault(str(parent), []).append(name)
        if len(hits) > 1:
            lines.append(
                f"NOTE {name} exists in several places: "
                + ", ".join(str(h.relative_to(root)) for h in hits[:4])
            )
    ok = _no_fail(lines)
    if len(folders) > 1:
        ok = False
        desc = "; ".join(f"{k or '.'}: {', '.join(v)}" for k, v in folders.items())
        lines.append(
            "FAIL deliverables are split across folders ("
            + desc
            + "). Put the entrypoint and every "
            "output in the one folder the task names (workspace root if none), and rerun there."
        )
    folder = next(iter(folders)) if len(folders) == 1 else None
    if ok:
        lines.append(
            f"PASS all {len(required)} required deliverables in ./{folder if folder not in (None, '.') else ''}: "
            + ", ".join(required)
        )
    return ok, lines, folder


def check_nested(required, nested_ok):
    """FAIL for required names inside a subfolder: listed outputs belong directly in the delivery folder."""
    nested = [n for n in required if len(Path(n).parts) > 1]
    if not nested or nested_ok:
        return True, []
    return False, [
        f"FAIL {n} is filed in a subfolder: deliver every listed output, scripts and their helper modules "
        "included, directly in the delivery folder (pass --nested-ok only if the task names this path)"
        for n in nested
    ]


def _local_imports(path):
    try:
        tree = ast.parse(Path(path).read_text())
    except (SyntaxError, UnicodeDecodeError, OSError):
        return set()
    mods = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            mods.add(node.module.split(".")[0])
    return mods


def check_imports(root, required):
    """Every local module imported by a required .py file must sit in that file's folder."""
    root = Path(root)
    lines = []
    for name in required:
        if not name.endswith(".py"):
            continue
        for script in find_all(root, name)[:1]:
            for mod in sorted(_local_imports(script)):
                if (script.parent / f"{mod}.py").exists() or (
                    script.parent / mod / "__init__.py"
                ).exists():
                    continue
                hits = [h for h in find_all(root, f"{mod}.py") if h.parent != script.parent]
                agents = root / ".agents"
                if not hits and agents.is_dir():
                    hits = sorted(agents.rglob(f"{mod}.py"))[:1]
                if hits:
                    lines.append(
                        f"FAIL {name} imports {mod}, found only at {hits[0].relative_to(root)}: "
                        f"copy it next to {name} and deliver it"
                    )
    return not lines, lines


def has_code(root, folder):
    """True if a code file lies in the root or the deliverable folder (depth <= 2, tool folders skipped)."""
    for base in {Path(root), Path(root) / (folder or ".")}:
        for dirpath, dirnames, files in os.walk(base):
            dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS and not d.startswith(".")]
            if len(Path(dirpath).relative_to(base).parts) >= 2:
                dirnames[:] = []
            if any(f.endswith(CODE_SUFFIXES) for f in files):
                return True
    return False


def check_env_record(root, folder):
    # sorted (the root first, then the names): the record that is named is the same in every run
    for d in sorted({Path(root), Path(root) / (folder or ".")}):
        for p in ENV_PATTERNS:
            for f in sorted(d.glob(p)):
                if f.is_file() and f.stat().st_size > 0:
                    return True, f"PASS environment record: {f.relative_to(root)}"
    return (
        False,
        "FAIL no environment record (write environment.txt with the interpreter path, python and package versions, and the run command)",
    )


def default_python(root):
    """The interpreter that stands for "python" in --rerun and --check: .venv of the workspace (root, then the
    current folder) BY ITS OWN PATH, else this interpreter. The link is not resolved: the resolved file is the
    base interpreter, which does not see the packages of the environment."""
    for home in dict.fromkeys((Path(root) / ".venv", Path.cwd() / ".venv")):
        for cand in (home / "bin/python", home / "Scripts/python.exe"):
            if cand.exists():
                return str(cand.absolute())
    return sys.executable


def _interpreter(value, root):
    """--python as an absolute path without resolving links (the rerun starts in another folder)."""
    if os.sep in value or (os.altsep and os.altsep in value):
        for base in (Path.cwd(), Path(root)):
            if (base / value).exists():
                return str((base / value).absolute())
        return value
    return shutil.which(value) or value


_ABSENT = object()


def _json_path(root, folder, fname):
    """The path that FNAME of a --json item or of --require stands for: in the delivery folder, else the first of
    that name below root. Two names are one file when os.path.realpath of their paths is the same (., .. and
    symbolic links resolved; a hard link is another file)."""
    path = Path(root) / (folder or ".") / fname
    if not path.exists():
        path = next(iter(find_all(root, fname)), path)
    return path


def _entry(data, key):
    """The entry KEY of a parsed JSON file: KEY/SUB/0 walks into objects and lists, and a name that is no such path
    is looked up as written at the top level (Hz/pixel). _ABSENT when the file has neither."""
    d = data
    for part in key.split("/"):
        if isinstance(d, dict) and part in d:
            d = d[part]
        elif isinstance(d, list) and part.isdigit() and int(part) < len(d):
            d = d[int(part)]
        else:
            return data.get(key, _ABSENT) if isinstance(data, dict) else _ABSENT
    return d


def _check_json(root, folder, spec):
    """(ok, lines, number of value checks, files stated to have no entries, the files of the items) for
    FILE:key,key/sub,key=LOW..HIGH items. An item without a key (FILE:) is the statement that the request names no
    entries for the file: a NOTE line, unless another item gives keys for that file (_json_path)."""
    lines = []
    nvalue = 0
    no_entries = []
    items = []
    for item in spec or []:
        fname, _, keys = item.partition(":")
        path = _json_path(root, folder, fname)
        items.append(
            (fname, path, os.path.realpath(path), [k.strip() for k in keys.split(",") if k.strip()])
        )
    with_keys = {file for _, _, file, keys in items if keys}
    for fname, path, file, keys in items:
        try:
            data = json.loads(path.read_text())
        except Exception as e:  # noqa: BLE001
            lines.append(f"FAIL {fname}: unreadable JSON ({e})")
            continue
        if not keys:
            if file not in with_keys:
                no_entries.append(fname)
                lines.append(
                    f"NOTE {fname}: no entries compared, stated that the request names none for it (--json {fname}:)"
                )
            continue
        missing = []
        present = []
        for key in keys:
            key, sep, rng = key.partition("=")
            d = _entry(data, key)
            if d is _ABSENT:
                missing.append(key)
                continue
            present.append(key)
            if not sep:
                continue
            try:
                lo, hi = (float(x) for x in rng.split("..", 1))
            except ValueError:
                lines.append(
                    f"FAIL {fname}: cannot read the range of {key}={rng}; write KEY=LOW..HIGH"
                )
                continue
            if isinstance(d, bool) or not isinstance(d, (int, float)):
                lines.append(f"FAIL {fname}: {key} is not a number ({str(d)[:40]!r})")
                continue
            good = lo <= d <= hi
            nvalue += 1
            lines.append(
                f"{'PASS' if good else 'FAIL'} {fname}: {key} = {d:.6g} (expected {rng}"
                + ("" if good else "; check units and scaling")
                + ")"
            )
        if missing:
            lines.append(f"FAIL {fname}: missing keys {missing}")
        else:
            lines.append(f"PASS {fname}: keys present ({', '.join(present)})")
    return _no_fail(lines), lines, nvalue, no_entries, {file for _, _, file, _ in items}


def _unlisted_json(root, folder, required, listed):
    """The required JSON names for whose file there is no --json item (listed: the files of the items); two names
    of one file count once. A name the system refuses has its FAIL line of --require and no file. Called after the
    check commands: the names stand for the files they lead to at the end of the call."""
    files = {}
    for name in required:
        if name.lower().endswith(".json"):
            try:
                files.setdefault(os.path.realpath(_json_path(root, folder, name)), name)
            except OSError:
                files[name] = name
    return [name for file, name in files.items() if file not in listed]


def check_json(root, folder, spec):
    """(ok, lines) for --json items FILE:key,key/sub (keys that must exist) and key=LOW..HIGH (number in range)."""
    return _check_json(root, folder, spec)[:2]


# ---- arrays: read here, or in the interpreter of the rerun when this one has no numpy (nibabel for NIfTI) ----------
def _arrays(path, key=""):
    """{name: array} of an .npy, .npz or NIfTI file (key: one array of an .npz)."""
    import numpy as np

    p = str(path)
    if p.endswith((".nii", ".nii.gz")):
        import nibabel as nib

        return {"": np.asanyarray(nib.load(p).dataobj)}
    if p.endswith(".npz"):
        with np.load(p) as z:
            if key and key not in z.files:
                raise ValueError(f"no array {key!r} in it; it holds {', '.join(z.files[:8])}")
            return {k: z[k] for k in ([key] if key else z.files)}
    return {"": np.load(p)}


def _job_median(path, key=""):
    import numpy as np

    arrs = _arrays(path, key)
    if len(arrs) != 1:
        raise ValueError(
            f"holds {len(arrs)} arrays ({', '.join(list(arrs)[:8])}): name one as FILE:ARRAY:LOW:HIGH"
        )
    name, a = next(iter(arrs.items()))
    cplx = bool(np.iscomplexobj(a))
    a = np.abs(a) if cplx else np.asarray(a, float)
    a = a[np.isfinite(a) & (a != 0)]
    return {"median": float(np.median(a)) if a.size else None, "array": name, "complex": cplx}


def _job_diff(delivered, fresh):
    """Largest difference between two array files, relative to the largest finite value of the second."""
    import numpy as np

    A, B = _arrays(delivered), _arrays(fresh)
    res = {"first": None, "worst": 0.0, "other": []}
    for k in sorted(set(A) | set(B)):
        tag = f"{k}: " if k else ""
        if k not in A or k not in B:
            res["other"].append(f"array {k} is in only one of the two files")
            continue
        x, y = A[k], B[k]
        if x.shape != y.shape:
            res["other"].append(f"{tag}shape {list(x.shape)} delivered, {list(y.shape)} rerun")
            continue
        if not all(np.issubdtype(v.dtype, np.number) or v.dtype == bool for v in (x, y)):
            if not np.array_equal(x, y):
                res["other"].append(f"{tag}values differ")
            continue
        kind = complex if np.iscomplexobj(x) or np.iscomplexobj(y) else float
        x, y = np.atleast_1d(x.astype(kind)), np.atleast_1d(y.astype(kind))
        with np.errstate(invalid="ignore"):
            d = np.abs(x - y)
        d[(x == y) | (np.isnan(x) & np.isnan(y))] = 0
        d[np.isnan(d)] = np.inf  # NaN or infinity on one side only
        if d.size and d.max() > 0:
            fin = np.abs(y[np.isfinite(y)])
            scale = float(fin.max()) if fin.size and fin.max() > 0 else 1.0
            if res["first"] is None:
                i = np.unravel_index(int(np.argmax(d > 0)), d.shape)
                res["first"] = (
                    f"{tag}index {[int(j) for j in i]}: {x[i]:.6g} delivered, {y[i]:.6g} rerun"
                )
            res["worst"] = max(res["worst"], float(d.max()) / scale)
    return res


_ARRAY_JOBS = {"median": _job_median, "diff": _job_diff}


def _array_job(python, job, *args):
    try:
        return _ARRAY_JOBS[job](*args)
    except ImportError as e:
        if not python:
            raise ValueError(f"{e}; pass --python <an interpreter that has it>") from None
        r = subprocess.run(
            [python, "-B", os.path.abspath(__file__), "--array-job", job, *args],
            capture_output=True,
            text=True,
            timeout=300,
        )
        if r.returncode != 0 or not r.stdout.strip():
            raise ValueError(
                f"{e}; also in {python}: {(r.stderr.strip().splitlines() or ['no output'])[-1]}. "
                "Pass --python <an interpreter that has it>"
            ) from None
        return json.loads(r.stdout.strip().splitlines()[-1])


def check_ranges(root, folder, spec, python=None):
    """(ok, lines) for --range items FILE:LOW:HIGH or FILE:ARRAY:LOW:HIGH. The median of the finite non-zero values
    (magnitude if complex) must lie in [LOW, HIGH]. python: interpreter that reads the file when this one cannot."""
    lines = []
    for item in spec or []:
        try:
            fname, lo, hi = item.rsplit(":", 2)
            if not fname or not float(lo) <= float(hi):
                raise ValueError(item)
        except ValueError:
            lines.append(
                f"FAIL range {item}: write FILE:LOW:HIGH with LOW <= HIGH (FILE:ARRAY:LOW:HIGH for an .npz with several arrays)"
            )
            continue
        key = ""
        if not find_all(root, fname) and ":" in fname:
            fname, key = fname.rsplit(":", 1)
        hits = find_all(root, fname)
        if not hits:
            lines.append(f"FAIL range {fname}: file not found")
            continue
        try:
            res = _array_job(python, "median", str(hits[0]), key)
        except Exception as e:  # noqa: BLE001
            lines.append(f"FAIL range {fname}: unreadable ({e})")
            continue
        name = fname + (f":{key}" if key else "")
        med = res["median"]
        if med is None:
            lines.append(f"FAIL median of {name}: no finite non-zero value in it")
            continue
        good = float(lo) <= med <= float(hi)
        lines.append(
            f"{'PASS' if good else 'FAIL'} median of {name} = {med:.4g} (expected {lo}..{hi}; "
            + ("magnitude of complex data; " if res.get("complex") else "")
            + "check units and scaling)"
        )
    return _no_fail(lines), lines


# ---- rerun in a fresh folder --------------------------------------------------------------------------------------
def _fresh_folder(avoid):
    """(new temporary folder, NOTE or None). The folder lies outside every folder in avoid (the workspace and the
    inputs): a copy of the inputs into a folder inside them would copy itself."""
    avoid = [Path(p).resolve() for p in avoid]
    first = Path(tempfile.gettempdir()).resolve()
    for cand in dict.fromkeys([first, Path("/tmp"), Path("/var/tmp")] + [a.parent for a in avoid]):
        cand = cand.resolve()
        if not cand.is_dir() or any(cand == a or a in cand.parents for a in avoid):
            continue
        try:
            tmp = Path(tempfile.mkdtemp(prefix="finish_check_", dir=cand))
        except OSError:
            continue
        return tmp, (
            None
            if cand == first
            else f"NOTE fresh folder in {cand}: {first} lies inside the workspace or the inputs"
        )
    raise OSError(
        "no writable temporary folder outside the workspace and the inputs; set TMPDIR to one"
    )


def _copy_code(scripts, tmp):
    """Copy the scripts and, transitively, every local module (file or package next to a script) they import."""
    todo = list(scripts)
    seen = set()
    while todo:
        src = todo.pop()
        if src in seen:
            continue
        seen.add(src)
        shutil.copy2(src, tmp / src.name)
        for mod in _local_imports(src) if src.suffix == ".py" else ():
            if (src.parent / f"{mod}.py").is_file():
                todo.append(src.parent / f"{mod}.py")
            elif (src.parent / mod / "__init__.py").is_file() and not (tmp / mod).exists():
                shutil.copytree(
                    src.parent / mod, tmp / mod, ignore=shutil.ignore_patterns("__pycache__")
                )
                for f in (src.parent / mod).rglob("*.py"):
                    todo += [
                        src.parent / f"{m}.py"
                        for m in _local_imports(f)
                        if (src.parent / f"{m}.py").is_file()
                    ]


def _copy_inputs(src, dst, max_bytes, skip=()):
    """Copy the folder src to dst. Returns (NOTE lines, reason); reason is set, and nothing is copied, when the regular
    files hold more than max_bytes. Not copied: COPY_SKIP folders, virtual environments, finish_check_* folders, the
    files in skip (resolved paths), dangling links, special files. A link stays a link, to its resolved target."""
    plan = []
    left_out = []
    total = 0
    for dirpath, dirnames, files in os.walk(src):
        here = Path(dirpath)
        rel = here.relative_to(src)
        keep = []
        for d in dirnames:
            p = here / d
            if p.is_symlink():
                files.append(d)
            elif (
                d in COPY_SKIP
                or d.startswith("finish_check_")
                or (p / "pyvenv.cfg").exists()
                or (p / "conda-meta").is_dir()
            ):
                left_out.append(str(rel / d))
            else:
                keep.append(d)
        dirnames[:] = keep
        plan.append((None, rel))
        for name in files:
            p = here / name
            if p.is_symlink():
                if p.exists():
                    plan.append((p, rel / name))
                else:
                    left_out.append(f"{rel / name} (dangling link)")
            elif skip and p.resolve() in skip:
                left_out.append(f"{rel / name} (named in --expect)")
            elif p.is_file():
                total += p.stat().st_size
                plan.append((p, rel / name))
            else:
                left_out.append(f"{rel / name} (not a regular file)")
    notes = (
        [
            f"NOTE inputs copy leaves out: {', '.join(sorted(left_out)[:8])}"
            + (f" and {len(left_out) - 8} more" if len(left_out) > 8 else "")
        ]
        if left_out
        else []
    )
    if total > max_bytes:
        return (
            notes,
            f"the inputs hold {total / 1e9:.2f} GB, more than --max-input-gb {max_bytes / 1e9:g}",
        )
    for p, rel in plan:
        if p is None:
            (dst / rel).mkdir(parents=True, exist_ok=True)
        elif p.is_symlink():
            try:
                os.symlink(p.resolve(), dst / rel)
            except OSError:
                if p.is_file():
                    shutil.copy2(p, dst / rel)
        else:
            shutil.copy2(p, dst / rel)
    return notes, None


def _snapshot(tmp):
    """{path: (size, time of last change)} of every file below tmp, byte-code caches left out."""
    snap = {}
    for dirpath, dirnames, files in os.walk(tmp):
        dirnames[:] = [d for d in dirnames if d != "__pycache__"]
        for f in files:
            p = os.path.join(dirpath, f)
            try:
                st = os.lstat(p)
            except OSError:
                continue
            snap[p] = (st.st_size, st.st_mtime_ns)
    return snap


def _numbers(obj, prefix=""):
    """{path: number} of the numeric leaves of a JSON value, in file order."""
    if isinstance(obj, bool) or obj is None:
        return {}
    if isinstance(obj, (int, float)):
        return {prefix or "/": float(obj)}
    if isinstance(obj, dict):
        return {k2: v2 for k, v in obj.items() for k2, v2 in _numbers(v, f"{prefix}/{k}").items()}
    if isinstance(obj, list):
        return {
            k2: v2 for i, v in enumerate(obj) for k2, v2 in _numbers(v, f"{prefix}/{i}").items()
        }
    return {}


def _compare(delivered, fresh, rtol, python):
    """(status, text): a delivered file against the file of that name the rerun wrote. JSON: numeric leaves;
    NPY/NPZ/NIfTI: arrays; other files: bytes. Without rtol a difference is a WARN that states the numbers."""
    name = delivered.name
    try:
        if delivered.read_bytes() == fresh.read_bytes():
            return "SAME", name
        if name.endswith(".json"):
            a, b = (
                _numbers(json.loads(delivered.read_text())),
                _numbers(json.loads(fresh.read_text())),
            )
            first = None
            worst = 0.0
            other = [
                f"{k} is a number in only one of the two files"
                for k in list(a) + list(b)
                if (k in a) != (k in b)
            ][:2]
            for k, x in a.items():
                if k not in b or x == b[k] or (x != x and b[k] != b[k]):
                    continue
                d = abs(x - b[k]) / max(abs(x), abs(b[k]))
                d = float("inf") if d != d else d
                first = first or f"{k} = {x:.6g} delivered, {b[k]:.6g} rerun"
                worst = max(worst, d)
        elif name.endswith(ARRAY_SUFFIXES):
            res = _array_job(python, "diff", str(delivered), str(fresh))
            first, worst, other = res["first"], res["worst"], res["other"][:2]
        else:
            return "NOTE", f"delivered {name} and the rerun differ in bytes (not compared by value)"
    except Exception as e:  # noqa: BLE001
        return "NOTE", f"delivered {name} was not compared with the rerun ({type(e).__name__}: {e})"
    if first is None and not other:
        return "SAME", name
    what = "; ".join(
        ([f"first difference {first}", f"largest relative difference {worst:.2g}"] if first else [])
        + other
    )
    if rtol is None:
        return "WARN", (
            f"delivered {name} differs from the rerun: {what} (a file older than the code, or a run without "
            "a fixed seed; --rtol X makes a difference above X a FAIL)"
        )
    if worst > rtol or other:
        return "FAIL", (
            f"delivered {name} differs from the rerun by more than --rtol {rtol:g}: {what}. "
            "Run the entrypoint again and deliver the fresh file, or fix the seed"
        )
    return "SAME", f"{name} (within --rtol {rtol:g}: {worst:.2g})"


def _hint(err, root, exe):
    m = re.search(r"No module named '?([A-Za-z_]\w*)", err)
    if not m:
        return []
    if find_all(root, m.group(1) + ".py") or find_all(root, m.group(1)):
        return [f"     -> {m.group(1)} is a local module: deliver it next to the entrypoint"]
    return [
        f"     -> {exe} cannot import {m.group(1)}: pass --python <the interpreter that ran the entrypoint>"
    ]


def _data_hint(err, command, tokens, src_in, bases, scripts):
    """What to pass when a rerun whose command has no {inputs} failed on a file that is not in the fresh folder."""
    if "{inputs}" in command:
        return ""
    lost = re.search(
        r"FileNotFoundError|NotADirectoryError|No such file or directory|does not exist|not found|cannot find",
        err,
        re.I,
    )
    named = next(
        (
            t
            for t in (x.split("=", 1)[-1] for x in tokens[1:])
            if t
            and t not in scripts
            and not t.startswith("-")
            and t in err
            and any((b / t).exists() for b in bases)
        ),
        None,
    )
    if src_in is None and (lost or named):
        return (
            " the clean folder has no data"
            + (f" ({named} of the workspace is not in it)" if named else "")
            + "; give the data folder as --inputs <folder> and write {inputs} in the command. Output of the run:"
        )
    if src_in is not None and lost:
        return (
            " the command does not use {inputs}; the copy of --inputs is {inputs} in the clean folder: write "
            "{inputs}/<file> in the command. Output of the run:"
        )
    return ""


def rerun(
    root,
    folder,
    command,
    inputs,
    expect,
    python,
    timeout,
    max_input_gb=2.0,
    rtol=None,
    keep=False,
    label="rerun",
    compare=True,
):
    """Run command in a fresh folder outside the workspace that holds the scripts it names, the local modules they
    import and a copy of inputs (a folder or file below root). Returns (ok, lines).
    expect: names the run must write; python: replaces "python"; timeout in s; max_input_gb: FAIL above this size of
    the inputs (they are copied into the fresh folder; the limit bounds that copy in time and disk); rtol: None = a delivered file that differs from the fresh one is a WARN, a number = FAIL above it;
    keep: keep the folder; label: start of the lines; compare: compare the fresh files with the delivered ones."""
    root = Path(root)
    lines = []
    try:
        tokens = shlex.split(command)
    except ValueError as e:
        return False, [
            f"FAIL {label}: cannot split the command ({e}); pass it as one quoted string"
        ]
    env = dict(os.environ)
    while tokens and re.fullmatch(r"[A-Za-z_]\w*=.*", tokens[0], re.S):
        k, _, v = tokens.pop(0).partition("=")
        env[k] = v
        lines.append(f"NOTE {label}: {k}={v} is set in the environment of the run")
    bases = (root, root / (folder or "."))
    scripts = {}
    for t in tokens:
        if t.endswith(SCRIPT_SUFFIXES):
            for base in bases:
                if (base / t).is_file():
                    scripts[t] = base / t
                    break
    if not scripts:
        return False, lines + [
            f"FAIL {label}: no script named in the command exists in {root} or ./{folder or ''}"
        ]
    src_in = root / inputs if inputs else None
    if src_in is not None and not src_in.exists():
        return False, lines + [f"FAIL {label}: inputs {inputs} not found"]
    if src_in is None and "{inputs}" in command:
        return False, lines + [f"FAIL {label}: the command uses {{inputs}}; pass --inputs <folder>"]
    try:
        tmp, note = _fresh_folder(
            [root] + ([src_in] if src_in is not None and src_in.is_dir() else [])
        )
    except OSError as e:
        return False, lines + [f"FAIL {label}: {e}"]
    lines += [note] if note else []
    ok, more = False, []
    try:
        ok, more = _rerun_in(
            tmp,
            root,
            bases,
            command,
            tokens,
            scripts,
            src_in,
            expect,
            python,
            timeout,
            max_input_gb * 1e9,
            rtol,
            label,
            compare,
            env,
            inputs,
        )
    except (OSError, ValueError, shutil.Error) as e:
        more = [f"FAIL {label}: {type(e).__name__}: {e}"]
    finally:
        if keep:
            more.append(f"NOTE {label}: the fresh folder is kept at {tmp}")
        else:
            shutil.rmtree(tmp, ignore_errors=True)
    return ok, lines + more


def _rerun_in(
    tmp,
    root,
    bases,
    command,
    tokens,
    scripts,
    src_in,
    expect,
    python,
    timeout,
    max_bytes,
    rtol,
    label,
    compare,
    env,
    inputs,
):
    lines = []
    out = tmp / "out"
    in_dst = tmp / "inputs"
    _copy_code(scripts.values(), tmp)
    if src_in is not None and src_in.is_dir():
        notes, stop = _copy_inputs(
            src_in.resolve(),
            in_dst,
            max_bytes,
            {(b / e).resolve() for e in expect or [] for b in bases},
        )
        lines += notes
        if stop:
            return False, lines + [
                f"FAIL {label}: {stop}; nothing was copied. Pass a smaller --inputs folder or a larger --max-input-gb"
            ]
    elif src_in is not None:
        in_dst.mkdir()
        shutil.copy2(src_in, in_dst / src_in.name)
    # the copy also answers to the folder's own name
    own = os.path.normpath(inputs) if inputs else ""
    if (
        own
        and not os.path.isabs(own)
        and own.split(os.sep)[0] not in (".", "..", "out")
        and not os.path.lexists(tmp / own)
    ):
        try:
            (tmp / own).parent.mkdir(parents=True, exist_ok=True)
            os.symlink(in_dst if src_in.is_dir() else in_dst / src_in.name, tmp / own)
        except OSError:
            pass
    parts = [t.replace("{inputs}", str(in_dst)).replace("{out}", str(out)) for t in tokens]
    parts = [str(tmp / Path(t).name) if t in scripts else t for t in parts]
    if parts[0] in ("python", "python3"):
        parts[0] = python
    elif (os.sep in parts[0] or (os.altsep and os.altsep in parts[0])) and not os.path.isabs(
        parts[0]
    ):
        parts[0] = next(
            (str((b / parts[0]).absolute()) for b in (Path.cwd(), root) if (b / parts[0]).exists()),
            parts[0],
        )
    for attempt in (1, 2):
        if "{out}" in command and attempt == 1:
            out.mkdir()  # {out} is an existing empty folder
        before = _snapshot(tmp)
        t0 = time.time()
        try:
            r = subprocess.run(
                parts, cwd=tmp, capture_output=True, text=True, timeout=timeout, env=env
            )
        except subprocess.TimeoutExpired:
            return False, lines + [
                f"FAIL {label} timed out after {timeout:.0f} s: pass --timeout <seconds> if the entrypoint needs longer"
            ]
        except OSError as e:
            return False, lines + [
                f"FAIL {label}: cannot start {parts[0]!r} ({e}). The command runs without a shell: "
                "start it with python or another interpreter"
            ]
        dt = time.time() - t0
        err = r.stderr or r.stdout
        if (
            attempt == 1
            and r.returncode != 0
            and out.is_dir()
            and str(out) in err
            and re.search(
                r"FileExistsError|IsADirectoryError|File exists|Is a directory|EEXIST|EISDIR", err
            )
        ):
            # the entrypoint creates {out} itself and refuses an existing folder, or writes one file there
            shutil.rmtree(out)
            for p in set(_snapshot(tmp)) - set(before):
                os.unlink(p)
            lines.append(
                f"NOTE {label}: the entrypoint does not take an existing {{out}}; run once more without the folder"
            )
            continue
        break
    if r.returncode != 0:
        tail = err.strip().splitlines()[-6:]
        return False, lines + [
            f"FAIL {label} exited {r.returncode} in a clean folder ({dt:.0f} s, interpreter {parts[0]}):"
            + _data_hint(err, command, tokens, src_in, bases, scripts)
        ] + ["     " + t for t in tail] + _hint(err, root, parts[0])
    after = _snapshot(tmp)
    written = sorted(p for p in after if before.get(p) != after[p])
    names = [os.path.relpath(p, out if p.startswith(str(out) + os.sep) else tmp) for p in written]
    if expect:
        missing = [e for e in expect if Path(e).name not in {Path(p).name for p in written}]
        if missing:
            return False, lines + [
                f"FAIL {label} finished but did not write {missing} ({dt:.0f} s); it wrote "
                + (", ".join(names[:6]) if names else "no file")
            ]
    elif "{out}" in command and not written:
        return False, lines + [
            f"FAIL {label} finished but wrote no file ({dt:.0f} s); {{out}} is a folder, a file argument takes {{out}}/NAME"
        ]
    elif "{out}" not in command:
        lines.append(
            "NOTE the command has no {out}; pass --expect <files> to check what the rerun writes"
        )
    lines.append(
        f"PASS {label} in a clean folder with {parts[0]} ({dt:.0f} s): wrote "
        + (
            ", ".join(names[:8]) + (f" and {len(names) - 8} more" if len(names) > 8 else "")
            if names
            else "no file"
        )
    )
    same = []
    for p, name in zip(written, names) if compare else ():
        delivered = next(
            (b / n for n in (name, Path(name).name) for b in reversed(bases) if (b / n).is_file()),
            None,
        )
        if delivered is None:
            continue
        status, text = _compare(delivered, Path(p), rtol, python)
        if status == "SAME":
            same.append(text)
        else:
            lines.append(f"{status} {text}")
    if same:
        lines.append(
            f"PASS delivered files equal to the rerun ({len(same)}): "
            + ", ".join(same[:8])
            + (" ..." if len(same) > 8 else "")
        )
    return _no_fail(lines), lines


# ---- end check of a unit, and the names in the brief ---------------------------------------------------------------
def _run_check(spec, python, timeout):
    """(ok, lines, n) of one --check command, run in the current folder; n = 1 if it compared the result with an
    expectation (a PASS or FAIL line), 0 if it exited 0 with NOT CHECKED lines only (it could not compare: no FAIL).
    Contract of an end check: one line per comparison that starts with PASS, FAIL, WARN or NOT CHECKED; exit status
    non-zero if any line is FAIL."""
    try:
        tokens = shlex.split(spec)
    except ValueError as e:
        return (
            False,
            [f"FAIL check: cannot split {spec!r} ({e}); pass the command as one quoted string"],
            0,
        )
    if not tokens:
        return False, ['FAIL check: empty command; pass --check "python <checker> <arguments>"'], 0
    if tokens[0] in ("python", "python3"):
        tokens[0] = python
    elif tokens[0].endswith(".py"):
        tokens.insert(0, python)
    i = next((i for i, t in enumerate(tokens) if t.endswith(".py")), None)
    name = Path(tokens[i]).name if i is not None else Path(tokens[0]).name
    # a bare name: the checker of an installed skill
    if i is not None and tokens[i] == name and not Path(name).exists():
        here = Path(__file__).resolve().parents
        hits = sorted(here[2].glob(f"*/scripts/{name}")) if len(here) > 2 else []
        if len(hits) > 1:
            return (
                False,
                [
                    f"FAIL check {name}: several skills ship it; pass its path ({', '.join(str(h) for h in hits)})"
                ],
                0,
            )
        if hits:
            tokens[i] = str(hits[0])
    try:
        r = subprocess.run(
            tokens,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
        )
    except subprocess.TimeoutExpired:
        return (
            False,
            [
                f"FAIL check {name} timed out after {timeout:.0f} s: pass --timeout <seconds> if it needs longer"
            ],
            0,
        )
    except OSError as e:
        return (
            False,
            [
                f"FAIL check {name}: cannot start {tokens[0]!r} ({e}). The command runs without a shell: start it with python"
            ],
            0,
        )
    found = [m.groups() for m in (STATUS.match(l.strip()) for l in r.stdout.splitlines()) if m]
    fails = [f"FAIL check {name}: {t}" for s, t in found if s == "FAIL"]
    others = [f"{s} check {name}: {t}" for s, t in found if s != "FAIL"]
    lines = (
        fails
        + others[:30]
        + (
            [f"NOTE check {name}: {len(others) - 30} more lines not shown"]
            if len(others) > 30
            else []
        )
    )
    if r.returncode != 0 and not fails:
        tail = (r.stderr or r.stdout).strip().splitlines()[-3:]
        lines.append(f"FAIL check {name} exited {r.returncode}: " + " | ".join(tail))
    elif not any(s in ("PASS", "FAIL") for s, _ in found):
        # the check says that it could not compare: no FAIL, not a check command
        if any(s == "NOT CHECKED" for s, _ in found):
            return True, lines, 0
        lines.append(
            f"FAIL check {name} printed no PASS, FAIL or NOT CHECKED line: it checked nothing"
        )
    return _no_fail(lines), lines, 1


def _json_strings(obj):
    """Every string of a JSON value: keys and string values, in file order."""
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield k
            yield from _json_strings(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _json_strings(v)


def _brief_occurrences(text):
    """(name, it is the value of an option) for every occurrence of a file name in the text of a request, in order.
    The text is read as it is, whatever the format (prose, Markdown, JSON, YAML): a name is a run of letters,
    digits, _ - . / that ends in a suffix of BRIEF_NAME and stands between BRIEF_SPLIT marks, so "curve.npy", and
    - curve.npy and (curve.npy). and ["a.npy","b.npy"] and out=curve.npy all count; round, square and curly
    brackets, sentence marks and paired * around it are dropped.
    Not names: URLs; patterns or templates (sub-*_vol.nii.gz, *_vol.nii.gz, {name}.json, <id>.npy); what stands
    in angle brackets (<volume.npy>, <path to volume.npy>: the placeholder of a usage line; < and > are never
    dropped, so a name that touches one is not taken). Of a path whose folder part is a template
    ({out}/curve.npy, <out>/curve.npy, $OUT/curve.npy, ~/curve.npy) the base name counts.
    The value of an option: the token before the name is an option of a command line (--word NAME, --word=NAME,
    -w NAME, also after the [ of an optional argument and across the backslash of a continued line).
    One step comes first for a text that is valid JSON: its strings (keys and values) are taken without their
    escapes, so that a name next to an escaped line break or inside escaped quotes in a string value is found."""
    try:
        text = "\n".join(_json_strings(json.loads(text)))
    except (ValueError, RecursionError):
        pass
    found = []
    before = ""
    for raw in BRIEF_SPLIT.split(BRIEF_URL.sub(" ", text)):
        if raw in ("", "\\"):
            continue
        tok = raw.rstrip(".!?")
        if tok[:1] == "*" == tok[-1:]:  # *name* is emphasis, *_name a pattern
            tok = tok.strip("*")
        tok = tok.lstrip("[{").rstrip("]}.!?*")  # < and > stay: <volume.npy> is a placeholder
        if not BRIEF_NAME.fullmatch(tok.lstrip("/")):
            tok = tok.rpartition("/")[2] if "/" in tok else ""
        if tok and len(tok) < 256 and BRIEF_NAME.fullmatch(tok.lstrip("/")):
            found.append((tok, bool(BRIEF_OPTION.fullmatch(before.lstrip("[")))))
        before = raw
    return found


def _check_brief(root, briefs, required, input_dirs, not_asked=()):
    """(ok, lines, undelivered, waived, nread, unread): the file names in the brief files (every file that came with
    the request) against the delivery. A name counts as present if it is in required, exists in the workspace or in
    an inputs folder, is a brief file itself or exists next to one. Every other name is undelivered (a WARN line),
    unless not_asked holds it or its base name: then it is waived and listed in a NOTE line. A name whose every
    occurrence in the brief files is the value of an option of a command (--target estimate.npy) is an argument of
    that command: it is not compared and is listed in one NOTE line. nread is the number of brief files whose names
    were compared; unread lists the brief files that are not text (a NOT CHECKED line each, no FAIL): the names of
    the request then count as not compared."""
    lines = []
    folders = []
    read = []
    unread = []
    option = {}  # name -> every occurrence is an option value
    for b in briefs:
        cands = (Path(b), Path(root) / b)
        path = next((p for p in cands if p.is_file()), None) or next(
            (p for p in cands if p.exists()), None
        )
        if path is None:
            lines.append(
                f"FAIL brief {b}: file not found; pass every file that came with the request"
            )
            continue
        if path.is_dir():
            lines.append(
                f"FAIL brief {b} is a folder: pass each file of the request in it by name (--brief FILE ...)"
            )
            continue
        with open(path, "rb") as fh:
            binary = b"\0" in fh.read(1 << 16)  # a data file is not read to its end
        text = "" if binary else path.read_text(encoding="utf-8-sig", errors="replace")
        if binary or "\0" in text:  # NUL bytes: no name can be read from it
            lines.append(
                f"NOT CHECKED brief {b}: not a text file; save the text of the request to a file and pass that"
            )
            unread.append(str(b))
            continue
        read.append(str(b))
        folders.append(path.parent)
        for n, is_value in _brief_occurrences(text):
            option[n] = option.get(n, True) and is_value
    names = [n for n, only in option.items() if not only]
    values = [n for n, only in option.items() if only]
    have = set(required) | {Path(r).name for r in required} | {Path(b).name for b in briefs}
    bases = [Path(root)] + [Path(root) / d for d in input_dirs if d]
    missing = [
        n
        for n in names
        if n not in have
        and Path(n).name not in have
        and not any(find_all(b, n) or find_all(b, Path(n).name) for b in bases)
        and not any((f / n).exists() for f in folders)
    ]
    waived = [n for n in missing if n in not_asked or Path(n).name in not_asked]
    missing = [n for n in missing if n not in waived]
    lines += [f"WARN named in the brief, not delivered: {n}" for n in missing]
    if waived:
        lines.append(
            "NOTE named in the brief, not delivered, stated as not asked (--not-asked): "
            + ", ".join(waived)
        )
    unused = [
        w
        for w in dict.fromkeys(not_asked)
        if w not in waived and w not in {Path(n).name for n in waived}
    ]
    if unused:
        lines.append(
            "NOTE --not-asked without effect (delivered, among the inputs, not compared, or not a file name of the "
            "--brief files): " + ", ".join(unused)
        )
    if values:
        lines.append(
            "NOTE named only as an option value of a command, not compared: "
            + ", ".join(values[:12])
            + (f" and {len(values) - 12} more" if len(values) > 12 else "")
        )
    if names and not missing:
        lines.append(
            f"NOTE brief: its {len(names)} file names are delivered or among the inputs"
            + (" or stated as not asked" if waived else "")
        )
    elif read and not names and not values:
        lines.append(
            "NOTE brief: no file name found in "
            + ", ".join(read)
            + ": nothing to compare the delivery with"
        )
    return _no_fail(lines), lines, missing, waived, len(read), unread


def _count(n, noun):
    return f"{n} {noun}{'' if n == 1 else 's'}"


def _named(names, where, limit=4):
    """Names for a last line that is not ALL PASS: the first few, then a count of the rest and the lines that hold
    them. A name that holds the letters of PASS (bandpass.npy) is left to those lines: only ALL PASS may hold that
    word in the last line, also for a reader that ignores the letter case."""
    shown = [n for n in names if "pass" not in n.lower()][:limit]
    rest = len(names) - len(shown)
    if not rest:
        return ", ".join(shown)
    return (
        ", ".join(shown) + f" and {rest} more" if shown else _count(rest, "name")
    ) + f" ({where} lines)"


def _last_line(ncheck, nvalue, nread, unread, undelivered, waived, unlisted, no_entries):
    """(last line, exit status) of a run without a FAIL line. ALL PASS (0) needs a --check command that ran and
    passed (ncheck > 0), a comparison of the names with the request (nread brief files, none of them unreadable)
    that leaves no name undelivered, and a --json item for every required JSON file (none unlisted). --range items
    and value checks of --json (nvalue) test unit and scale: they are counted in ALL PASS and do not replace a
    check command. Every other line is INCOMPLETE (2): the open items in this order, then what to add for each,
    without the word PASS. What the call stated ends the line: the names given to --not-asked (waived) and the
    JSON files for which --json FILE: stands alone (no_entries)."""
    is_open = []
    add = []
    if not ncheck:
        is_open.append("ACCURACY NOT CHECKED")
        add.append(
            'add --check "<end check of the unit, or a command of your own that compares the result with an expected value '
            'and prints a status line per comparison (--help)>"'
            + (
                f" ({_count(nvalue, 'value')} of --range and --json tested unit and scale only)"
                if nvalue
                else ""
            )
        )
    if unread or not nread:
        is_open.append("NAMES NOT COMPARED WITH THE REQUEST")
        add.append(
            f"save the text of {_named(unread, 'NOT CHECKED')} to a file and give that file to --brief"
            if unread
            else "add --brief <every file that came with the request: statement and any specification or protocol file>"
        )
    if undelivered:
        is_open.append(
            f"{_count(len(undelivered), 'file name').upper()} OF THE REQUEST NOT DELIVERED"
        )
        add.append(
            f"deliver {_named(undelivered, 'WARN')}, or add --not-asked NAME ... for a name the request does not ask you to deliver"
        )
    if unlisted:
        is_open.append(
            f"ENTRIES OF {_count(len(unlisted), 'JSON file').upper()} NOT COMPARED WITH THE REQUEST"
        )
        add.append(
            f"{ADD_ENTRIES} for {_named(unlisted, 'NOT CHECKED')}, or --json FILE: if it names none"
        )
    stated = {"not asked": waived, "no entries named in the request": no_entries}
    if not is_open:
        return (
            f"ALL PASS ({_count(ncheck, 'check command')}, {_count(nvalue, 'unit-and-scale value')}; names compared with "
            f"{_count(nread, 'request file')})"
            + "".join(f"; {what}: {', '.join(names)}" for what, names in stated.items() if names)
        ), 0
    return (
        "INCOMPLETE: "
        + ", ".join(is_open)
        + ": "
        + "; ".join(add)
        + "".join(
            f"; {what}: {_named(names, 'NOTE', len(names))}"
            for what, names in stated.items()
            if names
        )
    ), 2


def _items(values, whole):
    """The items of a list flag. One quoted argument that holds several items separated by blanks counts as several
    arguments, unless whole(value, parts) says that the value as given is one item (a file name with a blank)."""
    out = []
    for v in values:
        parts = v.split()
        if len(parts) > 1 and not whole(v, parts):
            out += parts
        else:
            out.append(v if len(parts) > 1 else v.strip() or v)
    return out


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["--array-job"]:  # internal: one array job in this interpreter
        try:
            print(json.dumps(_ARRAY_JOBS[argv[1]](*argv[2:])))
            return 0
        except Exception as e:  # noqa: BLE001
            print(f"{type(e).__name__}: {e}", file=sys.stderr)
            return 1
    ap = argparse.ArgumentParser(
        prog="finish_check.py",
        add_help=False,
        usage="finish_check.py --require NAME ... --brief FILE ... [--json FILE:KEYS ...] "
        '[--rerun "CMD" --inputs FOLDER] [--check "CMD"] (--help prints the manual)',
    )
    ap.add_argument("-h", "--help", action="store_true")
    ap.add_argument("--root", default=".")
    ap.add_argument("--require", nargs="+", action="extend", default=[])
    # --n is a second name of --nested-ok: as an abbreviation it would be ambiguous with --not-asked
    ap.add_argument("--nested-ok", "--n", action="store_true")
    ap.add_argument("--not-asked", nargs="+", action="extend", default=[])
    ap.add_argument("--rerun")
    ap.add_argument("--inputs")
    ap.add_argument("--inputs-alt")
    ap.add_argument("--expect", nargs="*", action="extend", default=[])
    ap.add_argument("--json", nargs="*", action="extend", default=[])
    ap.add_argument("--range", nargs="*", action="extend", default=[], dest="ranges")
    ap.add_argument("--check", action="append", default=[])
    ap.add_argument("--brief", nargs="+", action="extend", default=[])
    ap.add_argument("--rtol", type=float)
    ap.add_argument("--python")
    ap.add_argument("--timeout", type=float, default=1800)
    ap.add_argument("--max-input-gb", type=float, default=2.0)
    ap.add_argument("--keep-tmp", action="store_true")
    a = ap.parse_args(argv)
    if a.help:
        print(__doc__.strip())
        return 0
    if not (a.require or a.rerun or a.json or a.ranges or a.check):
        print(
            "NOTHING TO CHECK: pass --require with every deliverable name (--help prints the manual)"
        )
        return 2
    root = Path(a.root).resolve()
    log = []
    # --check commands that ran and passed; --range items and value checks of --json
    ncheck = nvalue = 0
    # a delivered name that holds a blank
    a.require = _items(a.require, lambda v, parts: bool(find_all(root, v)))
    a.expect = _items(a.expect, lambda v, parts: bool(find_all(root, v)))
    # a key that holds a blank
    a.json = _items(a.json, lambda v, parts: not all(":" in p for p in parts))
    a.ranges = _items(a.ranges, lambda v, parts: not all(p.count(":") >= 2 for p in parts))

    def run(label, fn, *args, rest=()):
        """One check: print its lines at once; an error of the caller is a FAIL line, not a traceback."""
        try:
            res = fn(*args)
        except (OSError, ValueError, shutil.Error) as e:
            # rest: what fn returns after ok and its lines, for a check that could not run
            res = (
                False,
                [f"FAIL {label}: {type(e).__name__}: {e}; see --help for the form of this flag"],
                *rest,
            )
        ok, lines = res[0], [res[1]] if isinstance(res[1], str) else list(res[1])
        if not ok and _no_fail(lines):
            lines.append(f"FAIL {label}")
        for l in lines:
            print(l, flush=True)
        log.extend(lines)
        return res

    folder = "."
    if a.require:
        folder = run("--require", check_location, root, a.require, rest=(None,))[2]
        run("--require", check_nested, a.require, a.nested_ok)
        run("--require", check_imports, root, a.require)
    if a.rerun or has_code(root, folder):
        run("environment record", check_env_record, root, folder)
    else:
        print("NOTE no code delivered: environment record not required", flush=True)
    python = _interpreter(a.python, root) if a.python else default_python(root)
    nvalue_json, no_entries, listed = run(
        "--json", _check_json, root, folder, a.json, rest=(0, (), ())
    )[2:]
    nvalue += nvalue_json
    if a.ranges:
        run("--range", check_ranges, root, folder, a.ranges, python)
        nvalue += len(a.ranges)
    ranged = {Path(s.split(":")[0]).name for s in a.ranges}
    for n in a.require:
        if n.endswith(ARRAY_SUFFIXES) and Path(n).name not in ranged:
            print(
                f"NOT CHECKED range {n}: add --range {n}:LOW:HIGH in the unit of the map",
                flush=True,
            )
    if a.rerun:
        print(f"NOTE rerun starts (limit {a.timeout:.0f} s): {a.rerun}", flush=True)
        ok = run(
            "--rerun",
            rerun,
            root,
            folder,
            a.rerun,
            a.inputs,
            a.expect,
            python,
            a.timeout,
            a.max_input_gb,
            a.rtol,
            a.keep_tmp,
        )[0]
        if a.inputs_alt and ok:
            run(
                "--inputs-alt",
                rerun,
                root,
                folder,
                a.rerun,
                a.inputs_alt,
                a.expect,
                python,
                a.timeout,
                a.max_input_gb,
                None,
                a.keep_tmp,
                "rerun on the second input",
                False,
            )
        elif a.inputs_alt:
            print(f"NOT RUN second input ({a.inputs_alt}): the first rerun failed", flush=True)
        elif a.inputs:
            print(
                "NOT RUN second input (--inputs-alt <folder>): other inputs of the same kind, same file names",
                flush=True,
            )
    else:
        print(
            "NOT RUN rerun: pass --rerun with the documented command to prove the entrypoint works from a clean folder",
            flush=True,
        )
    for spec in a.check:
        ok, _, compared = run("--check", _run_check, spec, python, a.timeout, rest=(0,))
        ncheck += compared if ok else 0
    undelivered = waived = unread = ()
    nread = 0
    if a.brief or a.not_asked:
        _, _, undelivered, waived, nread, unread = run(
            "--brief",
            _check_brief,
            root,
            a.brief,
            a.require,
            [a.inputs, a.inputs_alt],
            [n for v in a.not_asked for n in v.split()],
            rest=((), (), 0, ()),
        )
    unlisted = _unlisted_json(root, folder, a.require, listed)
    if unlisted:
        print(
            f"NOT CHECKED entries of {', '.join(unlisted)}: {ADD_ENTRIES}, taken from the request and not "
            "from the file (--json FILE: if it names none)",
            flush=True,
        )
    nfail = sum(l.startswith("FAIL") for l in log)
    if nfail:
        print(f"FIX THE FAIL LINES ({nfail})")
        return 1
    line, status = _last_line(
        ncheck, nvalue, nread, unread, undelivered, waived, unlisted, no_entries
    )
    print(line)
    return status


if __name__ == "__main__":
    sys.exit(main())
