#!/usr/bin/env python3
"""Tests for finish_check.py: python test_finish_check.py [folder that holds another finish_check.py]
Every case runs the check as a command on a small project in a temporary folder and prints PASS or FAIL.
Standard library only; the array cases need numpy and print SKIPPED without it."""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

try:
    import numpy as np
except ImportError:
    np = None

SCRIPTS = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent).resolve()
FC = str(SCRIPTS / "finish_check.py")
PY = sys.executable
BASE = Path(tempfile.mkdtemp(prefix="test_finish_")).resolve()
TMP = BASE / "tmp"
TMP.mkdir()
ENTRY = """import argparse, json, pathlib
ap = argparse.ArgumentParser(); ap.add_argument('--input'); ap.add_argument('--outdir'); a = ap.parse_args()
out = pathlib.Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
txt = pathlib.Path(a.input).read_text()
(out / 'result.json').write_text(json.dumps({'method': 'demo', 'n': len(txt), 'limitations': ['toy']}))
"""
RESULT = {"method": "demo", "n": 3, "limitations": ["toy"]}
CMD = "python run.py --input {inputs}/data.txt --outdir {out}"
REQ = ["run.py", "result.json", "README.md"]
# a call that requires result.json names an entry of it: a required JSON file without a --json item is an open item
ENTRIES = ("--json", "result.json:n")
fails = []


def project(name, entry=ENTRY, result=RESULT, split=False):
    d = BASE / name
    (d / "inputs").mkdir(parents=True)
    (d / "inputs" / "data.txt").write_text("abc")
    (d / "run.py").write_text(entry)
    out = d / "out" if split else d
    out.mkdir(exist_ok=True)
    (out / "result.json").write_text(json.dumps(result))
    (d / "README.md").write_text("readme")
    (d / "environment.txt").write_text("python 3")
    return d


def fc(d, *args, tmpdir=None, flags=("-B",), **environ):
    """(exit status, stdout + stderr) of finish_check.py --root d args, run in d (environ: variables for this run)."""
    try:
        r = subprocess.run(
            [PY, *flags, FC, "--root", str(d), *args],
            capture_output=True,
            text=True,
            timeout=120,
            env=dict(os.environ, TMPDIR=str(tmpdir or TMP), **environ),
            cwd=d,
        )
    except subprocess.TimeoutExpired:
        return "timeout", ""
    return r.returncode, r.stdout + r.stderr


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("" if ok else f"   [{str(detail)[-300:]!r}]"))
    if not ok:
        fails.append(name)


def last(out):
    return (out.strip().splitlines() or [""])[-1]


def size(d):
    return sum(p.stat().st_size for p in d.rglob("*") if p.is_file() and not p.is_symlink())


# The three last lines. A call without a FAIL line ends with ALL PASS (exit 0) only when a --check command passed,
# --brief left no name undelivered and every required JSON file has a --json item; else with
# INCOMPLETE: <open items>: <what to add> (exit 2).
ACC = "ACCURACY NOT CHECKED"
REQUEST = "NAMES NOT COMPARED WITH THE REQUEST"
NO_CHECK = (
    'add --check "<end check of the unit, or a command of your own that compares the result with an expected value '
    'and prints a status line per comparison (--help)>"'
)
NO_BRIEF = "add --brief <every file that came with the request: statement and any specification or protocol file>"
WAYS_OUT = "or add --not-asked NAME ... for a name the request does not ask you to deliver"


def allpass(ncheck=1, nvalue=0, nfiles=1):
    def count(n, noun):
        return f"{n} {noun}{'' if n == 1 else 's'}"

    return f"ALL PASS ({count(ncheck, 'check command')}, {count(nvalue, 'unit-and-scale value')}; names compared with {count(nfiles, 'request file')})"


def inc(code, out, items=f"{ACC}, {REQUEST}"):
    """No FAIL line, and the call left items open (by default both: no --check, no --brief): exit 2, and a last line
    INCOMPLETE: <items>: ... without the word PASS, in capitals or not."""
    return (
        code == 2
        and last(out).startswith(f"INCOMPLETE: {items}: ")
        and "pass" not in last(out).lower()
    )


RUN = (
    "--require",
    *REQ,
    *ENTRIES,
    "--rerun",
    CMD,
    "--inputs",
    "inputs",
    "--expect",
    "result.json",
    "--python",
    PY,
)

# ---- delivery checks (a call without --check and --brief is INCOMPLETE) ----------------------------------------------
d = project("complete")
code, out = fc(d, *RUN)
check(
    "complete deliverables with a working entrypoint: PASS rerun, no FAIL",
    inc(code, out) and "PASS rerun" in out and "FAIL" not in out,
    (code, out),
)
check(
    "... and the last line is INCOMPLETE (exit 2), because no check compared a result with an expectation and no request was read",
    code == 2 and last(out) == f"INCOMPLETE: {ACC}, {REQUEST}: {NO_CHECK}; {NO_BRIEF}",
    (code, last(out)),
)
d = project("split", split=True)
code, out = fc(d, "--require", *REQ)
check(
    "entrypoint in the root with outputs in out/ is reported as a split",
    code == 1 and "split across folders" in out,
    (code, out),
)
d = project("missing")
(d / "README.md").unlink()
code, out = fc(d, "--require", *REQ)
check(
    "a missing deliverable is reported",
    code == 1 and "missing deliverable: README.md" in out,
    (code, out),
)
d = project("broken", entry=ENTRY + "\nimport not_a_real_module_xyz\n")
code, out = fc(d, "--require", *REQ, "--rerun", CMD, "--inputs", "inputs", "--python", PY)
check(
    "an entrypoint that fails in a clean folder is reported with its error tail",
    code == 1 and "FAIL rerun exited" in out and "not_a_real_module_xyz" in out,
    (code, out),
)
d = project("expect")
code, out = fc(
    d,
    "--require",
    *REQ,
    "--rerun",
    CMD,
    "--inputs",
    "inputs",
    "--expect",
    "maps.npz",
    "--python",
    PY,
)
check(
    "an expected output that the rerun does not write is a FAIL",
    code == 1 and "did not write ['maps.npz']" in out,
    (code, out),
)
d = project("noenv")
(d / "environment.txt").unlink()
code, out = fc(d, "--require", *REQ)
check(
    "a missing environment record is a FAIL",
    code == 1 and "no environment record" in out,
    (code, out),
)
w = BASE / "writeup"
w.mkdir()
(w / "notes.json").write_text("{}")
(w / "notes.md").write_text("report")
code, out = fc(w, "--require", "notes.json", "notes.md", "--json", "notes.json:")
check(
    "a write-up without code needs no environment record",
    inc(code, out) and "environment record not required" in out,
    (code, out),
)
(w / "calc.py").write_text("print(1)")
code, out = fc(w, "--require", "notes.json", "notes.md")
check("... with a script it is required", code == 1 and "no environment record" in out, (code, out))
d = project("nested")
(d / "scripts").mkdir()
(d / "scripts" / "build.py").write_text("import helpers\nprint(1)")
(d / "scripts" / "helpers.py").write_text("X = 1")
code, out = fc(d, "--require", *REQ, "scripts/build.py")
check(
    "a listed script in a subfolder is a FAIL",
    code == 1 and "filed in a subfolder" in out,
    (code, out),
)
code, out = fc(d, "--require", *REQ, "scripts/build.py", "--nested-ok", *ENTRIES)
check("... unless --nested-ok", inc(code, out), (code, out))
code, out = fc(d, "--require", *REQ, "scripts/build.py", "--n", *ENTRIES)
check(
    "... or --n, a name of --nested-ok and not an ambiguous abbreviation next to --not-asked",
    inc(code, out) and "ambiguous" not in out,
    (code, out),
)
(d / "scripts" / "build.py").rename(d / "build.py")
code, out = fc(d, "--require", *REQ, "build.py")
check(
    "a script apart from the helper it imports is a FAIL",
    code == 1 and "imports helpers, found only at scripts/helpers.py" in out,
    (code, out),
)
(d / "scripts" / "helpers.py").rename(d / "helpers.py")
code, out = fc(d, "--require", *REQ, "build.py", "helpers.py", *ENTRIES)
check("... and has no FAIL with the helper next to it", inc(code, out), (code, out))

# ---- the last line says whether the accuracy was checked; --check runs the end check of a unit ----------------------
d = project("bare")
code, out = fc(d)
check(
    "a call with nothing to check exits 2 and does not print ALL PASS",
    code == 2 and "ALL PASS" not in out,
    (code, out),
)
(d / "request.md").write_text("Run run.py on inputs/data.txt. Deliver result.json.\n")
BR = ("--brief", "request.md")
code, out = fc(d, "--require", *REQ, *ENTRIES, *BR)
check(
    "a run that looked inside no deliverable ends with INCOMPLETE: ACCURACY NOT CHECKED (exit 2) and says what to add",
    code == 2 and "ALL PASS" not in out and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}",
    (code, out),
)
(d / "end_fail.py").write_text(
    "print('PASS file readable')\nprint('FAIL refit of 200 voxels: median difference 31 % (limit 5 %)')\nraise SystemExit(1)\n"
)
(d / "end_pass.py").write_text(
    "print('PASS refit of 200 voxels: median difference 0.4 % (limit 5 %)')\nprint('WARN 3 voxels at the fit bound')\n"
)
(d / "end_silent.py").write_text("print('looked at nothing')\n")
(d / "end_warn.py").write_text("print('NOT CHECKED units: no unit given')\n")
(d / "end_crash.py").write_text(
    "print('PASS file readable')\nraise RuntimeError('crashed half way')\n"
)
(d / "end_cwd.py").write_text("import os\nprint('PASS run in', os.getcwd())\n")
code, out = fc(d, "--require", *REQ, "--check", "python end_fail.py")
check(
    "--check: a FAIL line of the end check fails the finish check and is repeated with its number",
    code == 1
    and "FAIL check end_fail.py: refit of 200 voxels: median difference 31 %" in out
    and last(out) == "FIX THE FAIL LINES (1)",
    (code, out),
)
code, out = fc(d, "--require", *REQ, *ENTRIES, "--check", "python end_pass.py", *BR)
check(
    "--check: a passing end check is a check command: ALL PASS (1 check command, ...), its lines repeated",
    code == 0
    and last(out) == allpass(1, 0, 1)
    and "PASS check end_pass.py: refit of 200 voxels: median difference 0.4 %" in out
    and "WARN check end_pass.py: 3 voxels" in out,
    (code, out),
)
code, out = fc(d, "--require", *REQ, "--check", "python end_silent.py")
check(
    "--check: an end check that prints no PASS, FAIL or NOT CHECKED line fails",
    code == 1 and "printed no PASS, FAIL or NOT CHECKED line" in out,
    (code, out),
)
code, out = fc(d, "--require", *REQ, *ENTRIES, "--check", "python end_warn.py", *BR)
check(
    "--check: NOT CHECKED lines alone are no FAIL and no check command: INCOMPLETE, the accuracy is not checked",
    "NOT CHECKED check end_warn.py: units" in out
    and "FAIL" not in out
    and code == 2
    and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}",
    (code, out),
)
code, out = fc(
    d,
    "--require",
    *REQ,
    *ENTRIES,
    "--check",
    "python end_warn.py",
    "--check",
    "python end_pass.py",
    *BR,
)
check(
    "--check: a check that could not compare is not counted next to one that did",
    code == 0 and last(out) == allpass(1, 0, 1),
    (code, out),
)
code, out = fc(d, "--require", *REQ, "--check", "python end_crash.py")
check(
    "--check: a non-zero exit fails although a PASS line was printed",
    code == 1 and "FAIL check end_crash.py exited 1" in out and "crashed half way" in out,
    (code, out),
)
code, out = fc(d, "--require", *REQ, "--check", "python end_pass.py", "--check", "end_fail.py")
check(
    "--check is repeatable and a script name alone is run with the interpreter",
    code == 1 and "PASS check end_pass.py" in out and "FAIL check end_fail.py" in out,
    (code, out),
)
sub = d / "sub"
sub.mkdir()
(sub / "environment.txt").write_text("python 3")
(sub / "a.md").write_text("x")
code, out = fc(sub, "--require", "a.md", "--check", f"python {d / 'end_cwd.py'}")
check(
    "--check runs in the current folder",
    inc(code, out, REQUEST) and f"run in {sub}" in out,
    (code, out),
)
pkg = BASE / "pkg" / "skills"
(pkg / "workflow" / "scripts").mkdir(parents=True)
(pkg / "unit" / "scripts").mkdir(parents=True)
shutil.copy(FC, pkg / "workflow" / "scripts" / "finish_check.py")
(pkg / "unit" / "scripts" / "end_unit.py").write_text("print('PASS end check of the unit ran')\n")
r = subprocess.run(
    [
        PY,
        "-B",
        str(pkg / "workflow" / "scripts" / "finish_check.py"),
        "--require",
        *REQ,
        *ENTRIES,
        "--check",
        "end_unit.py",
    ],
    capture_output=True,
    text=True,
    cwd=d,
)
check(
    "--check: a bare checker name is found in the scripts folders of the installed skills",
    inc(r.returncode, r.stdout, REQUEST)
    and "PASS check end_unit.py: end check of the unit ran" in r.stdout,
    (r.returncode, r.stdout + r.stderr),
)
code, out = fc(d, "--require", *REQ, "--check", "no_such_program_xyz --flag")
check(
    "--check: a command that cannot start is a FAIL line, not a traceback",
    code == 1 and "cannot start" in out and "Traceback" not in out,
    (code, out),
)
(d / "values.json").write_text(json.dumps({"value": {"median": 7.0}, "solver": "lsq"}))
code, out = fc(
    d, "--require", *REQ, *ENTRIES, "--json", "values.json:solver,value/median=5..9", *BR
)
VALUES = " ({} of --range and --json tested unit and scale only)"
check(
    "--json KEY=LOW..HIGH: a number in range keeps its PASS line and is a unit-and-scale value, not a check of accuracy: INCOMPLETE (exit 2)",
    code == 2
    and "PASS values.json: value/median = 7 (expected 5..9)" in out
    and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}" + VALUES.format("1 value"),
    (code, out),
)
code, out = fc(d, "--require", *REQ, "--json", "values.json:value/median=0.005..0.009")
check(
    "--json KEY=LOW..HIGH: a number out of range fails with the number",
    code == 1 and "FAIL values.json: value/median = 7" in out,
    (code, out),
)
code, out = fc(d, "--require", *REQ, *ENTRIES, "--json", "values.json:solver", *BR)
check(
    "--json with keys only is not counted as a value",
    code == 2 and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}",
    (code, out),
)
code, out = fc(d, "--help")
flags = [
    "--root",
    "--require",
    "--nested-ok",
    "--rerun",
    "--inputs",
    "--inputs-alt",
    "--expect",
    "--rtol",
    "--json",
    "--range",
    "--check",
    "--brief",
    "--not-asked",
    "--python",
    "--timeout",
    "--max-input-gb",
    "--keep-tmp",
]
check(
    "--help is under 4,000 characters and names every flag",
    code == 0 and len(out) < 4000 and all(f in out for f in flags),
    (len(out), [f for f in flags if f not in out]),
)

# ---- the fresh folder: outside the inputs and the workspace, bounded, removed ---------------------------------------
d = project("tmp_in_inputs")
t = d / "inputs" / "tmp"
t.mkdir()
code, out = fc(d, *RUN, tmpdir=t)
check(
    "temporary folder set inside the inputs: the rerun passes and leaves no copy there",
    inc(code, out) and "PASS rerun" in out and not list(d.rglob("finish_check_*")),
    (code, out),
)
d = project("workspace_as_inputs")
(d / "data.txt").write_text("abc")
t = d / ".tmp"
t.mkdir()
before = size(d)
code, out = fc(
    d, "--require", *REQ, *ENTRIES, "--rerun", CMD, "--inputs", ".", "--python", PY, tmpdir=t
)
check(
    "workspace passed as --inputs with the temporary folder inside it: the rerun passes, the workspace does not grow",
    inc(code, out)
    and "PASS rerun" in out
    and size(d) <= before
    and not list(d.rglob("finish_check_*")),
    (code, size(d), before, out),
)
d = project("cleanup")
n0 = len(list(TMP.iterdir()))
code, out = fc(d, *RUN)
check(
    "the fresh folder is removed after a run without a FAIL",
    inc(code, out) and len(list(TMP.iterdir())) == n0,
    (code, list(TMP.iterdir()), out),
)
d = project("cleanup_fail", entry="raise SystemExit(3)\n")
code, out = fc(d, *RUN)
check(
    "... and after a failing run",
    code == 1 and len(list(TMP.iterdir())) == n0,
    (code, list(TMP.iterdir()), out),
)
code, out = fc(d, *RUN, "--keep-tmp")
kept = [p for p in TMP.iterdir() if p.name.startswith("finish_check_")]
check("--keep-tmp keeps it and says where", len(kept) == 1 and str(kept[0]) in out, (code, out))
for p in kept:
    shutil.rmtree(p)
d = project("dangling")
os.symlink(d / "nowhere", d / "inputs" / "dangling")
code, out = fc(d, *RUN)
check(
    "a dangling link in the inputs gives no traceback",
    inc(code, out) and "Traceback" not in out,
    (code, out),
)
d = project("linked")
(BASE / "store").mkdir()
(BASE / "store" / "big.bin").write_bytes(b"x" * 4096)
os.symlink(BASE / "store", d / "inputs" / "store")
code, out = fc(d, *RUN, "--max-input-gb", "0.000002")
check(
    "a link to a data folder is kept as a link, its content is not copied or counted",
    inc(code, out),
    (code, out),
)
(d / "inputs" / "own.bin").write_bytes(b"x" * 4096)
code, out = fc(d, *RUN, "--max-input-gb", "0.000002")
check(
    "inputs above --max-input-gb are a FAIL that names the flag",
    code == 1 and "--max-input-gb" in out and "Traceback" not in out,
    (code, out),
)
LIST = (
    ENTRY
    + """import sys
bad = [p.name for p in pathlib.Path(a.input).parent.rglob('*') if p.name in ('.git', '.agents', '.venv', '__pycache__', 'env_b')]
sys.exit(f'tool folders in the inputs copy: {bad}' if bad else 0)
"""
)
d = project("toolfolders", entry=LIST)
for sub in (".git", ".agents/skills", ".venv/bin", "__pycache__", "env_b/lib"):
    (d / sub).mkdir(parents=True)
    (d / sub / "f.txt").write_text("x")
(d / ".venv" / "pyvenv.cfg").write_text("home = /usr/bin\n")
(d / "env_b" / "pyvenv.cfg").write_text("home = /usr/bin\n")
(d / "data.txt").write_text("abc")
code, out = fc(d, "--require", *REQ, *ENTRIES, "--rerun", CMD, "--inputs", ".", "--python", PY)
check(
    "the copy of the inputs leaves out .git, .agents, caches and virtual environments (any name)",
    inc(code, out) and "leaves out" in out,
    (code, out),
)

# ---- the order in which the file system lists names does not reach the output ---------------------------------------
FILES = {
    "run.py": "try:\n    import fit_lib, skill_lib\nexcept ImportError:\n    pass\n" + ENTRY,
    "README.md": "readme",
    "inputs/data.txt": "abc",
    **{f"environment.{kind}": "python 3" for kind in ("ini", "lock", "cfg", "txt")},
    **{f"inputs/{name}/f": "" for name in ("node_modules", ".git", "__pycache__", ".ruff_cache")},
    **{
        f"{folder}/result.json": json.dumps(dict(RESULT, n=n)) for n, folder in enumerate("bdac", 1)
    },
    **{f"{folder}/fit_lib.py": "" for folder in ("lib_b", "lib_a")},
    **{f".agents/skills/{skill}/scripts/skill_lib.py": "" for skill in "zxwy"},
}
outs = []
for name, order in (("made_forwards", list(FILES)), ("made_backwards", list(FILES)[::-1])):
    d = BASE / name
    for rel in order:
        (d / rel).parent.mkdir(parents=True, exist_ok=True)
        (d / rel).write_text(FILES[rel])
    code, out = fc(d, *RUN, "--json", "result.json:n=3..3")
    outs.append(re.sub(r"\(\d+ s", "(N s", f"exit {code}\n{out}".replace(str(d), "<project>")))
check(
    "one project built twice, its files made in opposite orders, gives the same output",
    outs[0] == outs[1],
    [line for line in outs[0].splitlines() if line not in outs[1].splitlines()],
)
check(
    "where several files fit, a line lists them in the order of their names and a check takes the first of them "
    "(result.json of folder a, the module of lib_a and of skill w, environment.cfg)",
    all(
        line in out
        for out in outs
        for line in (
            "NOTE result.json exists in several places: a/result.json, b/result.json, c/result.json, d/result.json\n",
            "(.: run.py, README.md; a: result.json)",
            "FAIL run.py imports fit_lib, found only at lib_a/fit_lib.py: ",
            "FAIL run.py imports skill_lib, found only at .agents/skills/w/scripts/skill_lib.py: ",
            "PASS environment record: environment.cfg\n",
            "PASS result.json: n = 3 (expected 3..3)\n",
            "NOTE inputs copy leaves out: .git, .ruff_cache, __pycache__, node_modules\n",
        )
    ),
    outs,
)
d = project("two_records")
(d / "out").mkdir()
for name in REQ:
    (d / name).rename(d / "out" / name)
(d / "out" / "versions.txt").write_text("numpy")
named = {
    fc(d, "--require", *REQ, PYTHONHASHSEED=str(seed))[1]
    .partition("environment record: ")[2]
    .split("\n")[0]
    for seed in range(10)
}
check(
    "a record in the root and one in the deliverable folder: the line names the one in the root with every hash seed",
    named == {"environment.txt"},
    named,
)

# ---- the interpreter of the rerun ------------------------------------------------------------------------------------
d = project("venv", entry="import only_in_the_venv\n" + ENTRY)
mk = subprocess.run(
    [PY, "-m", "venv", "--without-pip", str(d / ".venv")], capture_output=True, text=True
)
vpy = d / ".venv" / "bin" / "python"
if mk.returncode == 0 and vpy.exists():
    sp = subprocess.run(
        [str(vpy), "-c", "import sysconfig; print(sysconfig.get_paths()['purelib'])"],
        capture_output=True,
        text=True,
    ).stdout.strip()
    Path(sp, "only_in_the_venv.py").write_text("VALUE = 7\n")
    args = (
        "--require",
        *REQ,
        *ENTRIES,
        "--rerun",
        CMD,
        "--inputs",
        "inputs",
        "--expect",
        "result.json",
    )
    code, out = fc(d, *args)
    check(
        "the rerun runs in the workspace .venv by default (a module installed only there imports)",
        inc(code, out),
        (code, out),
    )
    code, out = fc(d, *args, "--python", ".venv/bin/python")
    check(
        "--python with a relative path works (the rerun starts in another folder)",
        inc(code, out) and "Traceback" not in out,
        (code, out),
    )
    code, out = fc(
        d,
        "--require",
        *REQ,
        *ENTRIES,
        "--rerun",
        ".venv/bin/python run.py --input {inputs}/data.txt --outdir {out}",
        "--inputs",
        "inputs",
    )
    check(
        "a command that starts with the relative path of the interpreter works",
        inc(code, out) and "Traceback" not in out,
        (code, out),
    )
    shutil.rmtree(d / ".venv")
    code, out = fc(d, *args)
    check(
        "a module the interpreter lacks: the FAIL names the interpreter and --python",
        code == 1 and "--python" in out and PY in out,
        (code, out),
    )
else:
    print("SKIPPED interpreter cases: the venv module is not available")
code, out = fc(
    project("nostart"),
    "--require",
    *REQ,
    "--rerun",
    "no_such_program_xyz run.py --input {inputs}/data.txt --outdir {out}",
    "--inputs",
    "inputs",
)
check(
    "a command that cannot start is a FAIL line, not a traceback",
    code == 1 and "cannot start" in out and "Traceback" not in out,
    (code, out),
)
ENVENTRY = (
    ENTRY + "import os\nassert os.environ.get('MRF_TEST_FLAG') == '2', 'assignment not passed on'\n"
)
d = project("envprefix", entry=ENVENTRY)
code, out = fc(
    d,
    "--require",
    *REQ,
    *ENTRIES,
    "--rerun",
    "MRF_TEST_FLAG=2 " + CMD,
    "--inputs",
    "inputs",
    "--python",
    PY,
)
check(
    "NAME=VALUE in front of the command is set for the rerun, with a NOTE",
    inc(code, out) and "NOTE rerun: MRF_TEST_FLAG=2" in out,
    (code, out),
)
d = project("slow", entry="import time\ntime.sleep(20)\n")
code, out = fc(d, *RUN, "--timeout", "1")
check(
    "a rerun over --timeout is a FAIL that names the flag",
    code == 1 and "timed out after 1 s" in out and "--timeout" in out,
    (code, out),
)
code, out = fc(project("limit"), *RUN)
check(
    "the limit is printed before the rerun (1800 s by default) and the elapsed time after it",
    inc(code, out)
    and "NOTE rerun starts (limit 1800 s)" in out
    and any(l.startswith("PASS rerun") and " s)" in l for l in out.splitlines()),
    (code, out),
)
code, out = fc(project("noinputs"), "--require", *REQ, "--rerun", CMD, "--python", PY)
check(
    "{inputs} without --inputs is a FAIL that says so",
    code == 1 and "pass --inputs" in out,
    (code, out),
)
LITERAL = "python run.py --input inputs/data.txt --outdir {out}"
d = project("nodata")
code, out = fc(d, "--require", *REQ, "--rerun", LITERAL, "--python", PY)
fail = [l for l in out.splitlines() if l.startswith("FAIL rerun")]
check(
    "a command that names the data folder literally, without --inputs: the FAIL line says that the clean folder has no data and what to pass",
    code == 1
    and len(fail) == 1
    and "the clean folder has no data" in fail[0]
    and "--inputs <folder>" in fail[0]
    and "{inputs}" in fail[0],
    (code, out),
)
code, out = fc(
    d, "--require", *REQ, *ENTRIES, "--rerun", LITERAL, "--inputs", "inputs", "--python", PY
)
check(
    "... with --inputs inputs the same command passes (the copy is reachable under the name of the folder)",
    inc(code, out) and "PASS rerun" in out,
    (code, out),
)
d = project("ownname")
(d / "inputs").rename(d / "scans")
code, out = fc(
    d,
    "--require",
    *REQ,
    *ENTRIES,
    "--rerun",
    "python run.py --input scans/data.txt --outdir {out}",
    "--inputs",
    "scans",
    "--python",
    PY,
)
check(
    "... and so does a data folder of another name (--inputs scans, scans/data.txt in the command)",
    inc(code, out) and "PASS rerun" in out,
    (code, out),
)
d = project("nodata2", entry=ENTRY + 'raise ValueError("fit did not converge")\n')
code, out = fc(
    d, "--require", *REQ, "--rerun", "python run.py --input run.py --outdir {out}", "--python", PY
)
check(
    "a rerun that fails for another reason gets no line about data",
    code == 1 and "did not converge" in out and "no data" not in out,
    (code, out),
)

# ---- what the rerun must write, and local modules ---------------------------------------------------------------------
d = project("expect_in_inputs")
(d / "inputs" / "maps.npz").write_bytes(b"x")
code, out = fc(
    d,
    "--require",
    *REQ,
    "--rerun",
    CMD,
    "--inputs",
    "inputs",
    "--expect",
    "maps.npz",
    "--python",
    PY,
)
check(
    "--expect is not satisfied by a file of that name in the inputs",
    code == 1 and "did not write ['maps.npz']" in out,
    (code, out),
)
d = project("expect_stale", entry='print("writes nothing")\n')
(d / "data.txt").write_text("abc")
code, out = fc(
    d,
    "--require",
    *REQ,
    "--rerun",
    "python run.py",
    "--inputs",
    ".",
    "--expect",
    "result.json",
    "--python",
    PY,
)
check(
    "... nor by the delivered output when the workspace is the inputs",
    code == 1 and "did not write ['result.json']" in out,
    (code, out),
)
d = project("helper_module", entry="import helpers\nimport pkg.inner\n" + ENTRY)
(d / "helpers.py").write_text("import second\nX = 1\n")
(d / "second.py").write_text("Y = 2\n")
(d / "pkg").mkdir()
(d / "pkg" / "__init__.py").write_text("")
(d / "pkg" / "inner.py").write_text("Z = 3\n")
code, out = fc(
    d,
    "--require",
    *REQ,
    "helpers.py",
    "second.py",
    *ENTRIES,
    "--rerun",
    CMD,
    "--inputs",
    "inputs",
    "--python",
    PY,
)
check(
    "an entrypoint with its helper modules (file, package, transitive) delivered next to it reruns",
    inc(code, out) and "PASS rerun" in out,
    (code, out),
)
d = project("agents_only", entry="import skill_helper\n" + ENTRY)
(d / ".agents" / "skills").mkdir(parents=True)
(d / ".agents" / "skills" / "skill_helper.py").write_text("X = 1\n")
code, out = fc(d, "--require", *REQ, "--rerun", CMD, "--inputs", "inputs", "--python", PY)
check(
    "an import that resolves only under .agents still fails",
    code == 1 and "skill_helper" in out,
    (code, out),
)
FILEARG = """import argparse, json
ap = argparse.ArgumentParser(); ap.add_argument('--input'); ap.add_argument('--output'); a = ap.parse_args()
open(a.output, 'w').write(json.dumps({'method': 'demo', 'n': len(open(a.input).read()), 'limitations': ['toy']}))
"""
d = project("file_argument", entry=FILEARG)
for form in ("{out}/result.json", "{out}"):
    code, out = fc(
        d,
        "--require",
        *REQ,
        *ENTRIES,
        "--rerun",
        "python run.py --input {inputs}/data.txt --output " + form,
        "--inputs",
        "inputs",
        "--python",
        PY,
    )
    check(
        f"an output-file argument given as {form} ends with PASS rerun",
        inc(code, out) and "PASS rerun" in out,
        (code, out),
    )
d = project(
    "makedirs", entry=ENTRY.replace("out.mkdir(parents=True, exist_ok=True)", "out.mkdir()")
)
code, out = fc(d, *RUN)
check(
    "an entrypoint that creates {out} itself and refuses an existing folder passes",
    inc(code, out) and "PASS rerun" in out and "FAIL" not in out,
    (code, out),
)
d = project("no_mkdir", entry=ENTRY.replace("out.mkdir(parents=True, exist_ok=True)", "pass"))
code, out = fc(d, *RUN)
check(
    "an entrypoint that writes into {out} without creating it passes ({out} exists)",
    inc(code, out) and "PASS rerun" in out,
    (code, out),
)

# ---- delivered outputs against what the delivered code writes ---------------------------------------------------------
d = project("stale", result=dict(RESULT, n=999))
code, out = fc(d, *RUN)
check(
    "a delivered output that differs from the rerun is a WARN with both numbers and no FAIL",
    inc(code, out)
    and "WARN delivered result.json differs from the rerun" in out
    and "/n = 999 delivered, 3 rerun" in out,
    (code, out),
)
code, out = fc(d, *RUN, "--rtol", "1e-6")
check(
    "... and a FAIL with --rtol",
    code == 1
    and "FAIL delivered result.json differs from the rerun by more than --rtol 1e-06" in out,
    (code, out),
)
code, out = fc(d, *RUN, "--rtol", "2")
check(
    "... and passes within a wide --rtol", inc(code, out) and "within --rtol 2" in out, (code, out)
)
d = project("fresh")
code, out = fc(d, *RUN, "--rtol", "0")
check(
    "a delivered output equal to the rerun passes; the comparison is not a check of accuracy",
    inc(code, out) and "PASS delivered files equal to the rerun (1): result.json" in out,
    (code, out),
)

# ---- second input, names in the brief, repeated flags -----------------------------------------------------------------
FIXED = ENTRY + "assert len(txt) == 3, 'this script only handles 3 characters'\n"
d = project("second_input", entry=FIXED)
(d / "alt").mkdir()
(d / "alt" / "data.txt").write_text("abcdefg")
code, out = fc(d, *RUN)
check(
    "without --inputs-alt one line says that no second input was run",
    inc(code, out) and "NOT RUN second input (--inputs-alt <folder>)" in out,
    (code, out),
)
code, out = fc(d, *RUN, "--inputs-alt", "alt")
check(
    "--inputs-alt: an entrypoint with a size fitted to the first input fails on the second",
    code == 1
    and "FAIL rerun on the second input exited 1" in out
    and "only handles 3 characters" in out,
    (code, out),
)
(d / "run.py").write_text(ENTRY)
code, out = fc(d, *RUN, "--inputs-alt", "alt")
check(
    "--inputs-alt: an entrypoint that takes both inputs passes, without comparing the second output",
    inc(code, out) and "PASS rerun on the second input" in out and "WARN" not in out,
    (code, out),
)
d = project("brief")
(d / "request.md").write_text(
    "Fit the data in `inputs/data.txt` with run.py.\nDeliver **result.json**, a figure (fig_t1.png), and README.md.\n"
    "See https://example.org/guide.pdf and files like sub-*_T1w.nii.gz.\n"
)
code, out = fc(d, "--require", *REQ, *ENTRIES, "--brief", "request.md")
warns = [l for l in out.splitlines() if l.startswith("WARN")]
check(
    "--brief: a file name in the request that is not delivered is a WARN (inputs, delivered files, links and patterns are not)",
    inc(code, out, f"{ACC}, 1 FILE NAME OF THE REQUEST NOT DELIVERED")
    and warns == ["WARN named in the brief, not delivered: fig_t1.png"],
    (code, out),
)
code, out = fc(d, "--require", *REQ, "--brief", "no_such_brief.md")
check(
    "--brief: a missing brief file is a FAIL line, not a traceback",
    code == 1 and "FAIL brief no_such_brief.md" in out and "Traceback" not in out,
    (code, out),
)


# ---- the three last lines: ALL PASS only after a passing --check and --brief with every file that came with the request ----
def delivery(name):
    """A complete small delivery (fit.py, summary.json, notes.md), an end check that passes, and a request in two
    files: request.md (prose) names what is delivered, protocol.json also names figure.png, which is not there."""
    d = BASE / name
    (d / "inputs").mkdir(parents=True)
    (d / "inputs" / "data.txt").write_text("1 2 3 4")
    (d / "fit.py").write_text("print(1)\n")
    (d / "summary.json").write_text(json.dumps({"slope": 2.0}))
    (d / "notes.md").write_text("notes")
    (d / "versions.txt").write_text("python 3")
    (d / "end_ok.py").write_text(
        "print('PASS slope 2.0: within 1 % of the slope of the simulated line')\n"
    )
    (d / "request.md").write_text(
        "Fit a line to `inputs/data.txt` with fit.py.\nDeliver `summary.json` (the slope) and notes.md.\n"
    )
    (d / "protocol.json").write_text(
        json.dumps({"points": 4, "outputs": ["summary.json", "figure.png"]}, indent=1)
    )
    return d


REQUIRE = ("--require", "fit.py", "summary.json", "notes.md")
# the entry of summary.json stands before the names: some calls add a name
NAMES = ("--json", "summary.json:slope", *REQUIRE)
DELIV = (*NAMES, "--check", "python end_ok.py")
BOTH = ("--brief", "request.md", "protocol.json")
VALUE = ("--json", "summary.json:slope=1.5..2.5")
ONE = "1 FILE NAME OF THE REQUEST NOT DELIVERED"
d = delivery("names")
code, out = fc(d, *DELIV, *VALUE, "--brief", "request.md")
code2, out2 = fc(d, *DELIV, "--brief", "request.md")
check(
    "a correct delivery, a passing --check and --brief on a request that names only delivered files and inputs: ALL PASS, exit 0; "
    "the line counts the check commands, the unit-and-scale values and the request files",
    code == 0
    and last(out)
    == "ALL PASS (1 check command, 1 unit-and-scale value; names compared with 1 request file)"
    and code2 == 0
    and last(out2)
    == "ALL PASS (1 check command, 0 unit-and-scale values; names compared with 1 request file)",
    (code, out, code2, out2),
)
code, out = fc(d, *DELIV)
check(
    "a correct delivery with a passing --check and no --brief: INCOMPLETE (exit 2): the names were not compared with the request; "
    "the line asks for every file of it",
    code == 2 and last(out) == f"INCOMPLETE: {REQUEST}: {NO_BRIEF}",
    (code, out),
)
steps = {}
code, out2 = fc(d, *DELIV, *BOTH)
steps[
    "with both files: exit 2, a WARN for the name, INCOMPLETE with the name and both ways out"
] = (
    code == 2
    and [l for l in out2.splitlines() if l.startswith("WARN")]
    == ["WARN named in the brief, not delivered: figure.png"]
    and last(out2) == f"INCOMPLETE: {ONE}: deliver figure.png, {WAYS_OUT}"
)
code, out3 = fc(d, *NAMES, *BOTH)
steps["... and without a --check the last line names both"] = code == 2 and last(out3) == (
    f"INCOMPLETE: {ACC}, {ONE}: {NO_CHECK}; deliver figure.png, {WAYS_OUT}"
)
code, out4 = fc(d, *DELIV, *BOTH, "--not-asked", "figure.png")
steps[
    "with --not-asked figure.png: ALL PASS, the name in a NOTE line and at the end of the last line"
] = (
    code == 0
    and last(out4) == allpass(1, 0, 2) + "; not asked: figure.png"
    and "WARN" not in out4
    and "NOTE named in the brief, not delivered, stated as not asked (--not-asked): figure.png"
    in out4.splitlines()
)
code, out5 = fc(d, *NAMES, *BOTH, "--not-asked", "figure.png")
steps["... and INCOMPLETE keeps the waived name at its end"] = (
    code == 2 and last(out5) == f"INCOMPLETE: {ACC}: {NO_CHECK}; not asked: figure.png"
)
(d / "figure.png").write_bytes(b"png")
DELIV4 = (*NAMES, "figure.png", "--check", "python end_ok.py")
code, out6 = fc(d, *DELIV4, *BOTH)
steps["after the file is delivered: ALL PASS, 2 request files"] = (
    code == 0 and last(out6) == allpass(1, 0, 2) and "WARN" not in out6
)
check(
    "a request in two files whose specification file names one more file: with both files a WARN and INCOMPLETE (exit 2) "
    "that names the file; ALL PASS once the file is delivered or stated with --not-asked",
    all(steps.values()),
    [last(o) for o in (out2, out3, out4, out5, out6)]
    + ["steps that failed: " + " | ".join(k for k, v in steps.items() if not v)],
)
code, out = fc(d, *DELIV4, *BOTH, "--not-asked", "figure.png table.csv")
check(
    "--not-asked for a name that is delivered or that the request does not hold changes nothing and says so (one quoted argument, two names)",
    code == 0
    and last(out) == allpass(1, 0, 2)
    and "NOTE --not-asked without effect" in out
    and out.count("figure.png, table.csv") == 1,
    (code, out),
)
(d / "plan.yaml").write_text(
    "outputs:\n  - summary.json\n  - table.csv\n  - maps/curve.npy\n"
    + "".join(f"  - fig_{c}.png\n" for c in "abcd")
)
code, out = fc(d, *DELIV4, *BOTH, "plan.yaml", "--not-asked", "fig_d.png")
check(
    "several undelivered names (a YAML list): one WARN each, a NOTE for the waived one, INCOMPLETE (exit 2) gives the count and the first four, "
    "then the waived name",
    code == 2
    and out.count("WARN named in the brief, not delivered: ") == 5
    and "(--not-asked): fig_d.png\n" in out
    and last(out)
    == "INCOMPLETE: 5 FILE NAMES OF THE REQUEST NOT DELIVERED: deliver table.csv, maps/curve.npy, fig_a.png, fig_b.png "
    f"and 1 more (WARN lines), {WAYS_OUT}; not asked: fig_d.png",
    (code, out),
)
(d / "filters.md").write_text(
    "Deliver summary.json, LOWPASS_kernel.npy, bandpass_kernel.npy and table.csv.\n"
)
code, out = fc(d, *DELIV, "--brief", "filters.md", "--not-asked", "bandpass_kernel.npy")
check(
    "an undelivered or waived name that holds the letters of PASS stays in its WARN or NOTE line and out of the last line: "
    "INCOMPLETE holds no PASS, in capitals or not",
    code == 2
    and "WARN named in the brief, not delivered: LOWPASS_kernel.npy" in out
    and "(--not-asked): bandpass_kernel.npy" in out
    and "pass" not in last(out).lower()
    and last(out)
    == "INCOMPLETE: 2 FILE NAMES OF THE REQUEST NOT DELIVERED: deliver table.csv and 1 more "
    f"(WARN lines), {WAYS_OUT}; not asked: 1 name (NOTE lines)",
    (code, out),
)
(d / "plain.md").write_text("Fit a line to the data and describe the result in a short note.\n")
code, out = fc(d, *DELIV, "--brief", "plain.md")
check(
    "a request that names no file: ALL PASS, and a NOTE that there was nothing to compare",
    code == 0
    and last(out) == allpass(1, 0, 1)
    and "NOTE brief: no file name found in plain.md" in out,
    (code, out),
)
(d / "own_check.py").write_text(
    "import json\nprint('PASS slope' if abs(json.load(open('summary.json'))['slope'] - 2.0) < 0.02 else 'FAIL slope')\n"
)
code, out = fc(d, *NAMES, "--check", "python own_check.py", "--brief", "request.md")
(d / "summary.json").write_text(json.dumps({"slope": 2.8}))
code2, out2 = fc(d, *NAMES, "--check", "python own_check.py", "--brief", "request.md")
(d / "summary.json").write_text(json.dumps({"slope": 2.0}))
check(
    "--check with a command of the caller (two lines that compare the result with the expected value and print PASS or FAIL) counts as "
    "a check command: ALL PASS (1 check command, ...); its FAIL line fails the check",
    code == 0
    and "PASS check own_check.py: slope" in out
    and last(out) == allpass(1, 0, 1)
    and code2 == 1
    and "FAIL check own_check.py: slope" in out2
    and last(out2) == "FIX THE FAIL LINES (1)",
    (code, out, code2, out2),
)
code, out = fc(d, *DELIV, "--brief", "inputs")
check(
    "--brief with a folder is a FAIL line that asks for the files by name (folders are not walked)",
    code == 1
    and "FAIL brief inputs is a folder" in out
    and "--brief FILE ..." in out
    and "Traceback" not in out,
    (code, out),
)
(d / "request.pdf").write_bytes(b"%PDF-1.7\n\x00\x01\x02 summary.json figure_2.png\n")
NOT_TEXT = "NOT CHECKED brief request.pdf: not a text file; save the text of the request to a file and pass that"
SAVE = (
    f"INCOMPLETE: {REQUEST}: save the text of request.pdf to a file and give that file to --brief"
)
code, out = fc(d, *DELIV, "--brief", "request.pdf")
code2, out2 = fc(d, *DELIV, "--brief", "request.md", "request.pdf")
check(
    "--brief with a file that is not text (NUL bytes): a NOT CHECKED line, no FAIL and no name read from it; the names count as not "
    "compared: INCOMPLETE (exit 2), also next to a brief file that is text",
    code == 2
    and NOT_TEXT in out.splitlines()
    and "FAIL" not in out
    and "WARN" not in out
    and last(out) == SAVE
    and code2 == 2
    and NOT_TEXT in out2.splitlines()
    and "FAIL" not in out2
    and last(out2) == SAVE,
    (code, out, code2, out2),
)
(d / "end_bad.py").write_text(
    "print('FAIL slope 2.0: 40 % from the slope of the simulated line')\n"
)
runs = [
    # a missing deliverable, no --check, no --brief
    fc(d, *NAMES, "table.csv"),
    # a FAIL of the check; all else open
    fc(
        d,
        *NAMES,
        "--check",
        "python end_bad.py",
        "--brief",
        "protocol.json",
        "request.pdf",
        "plan.yaml",
    ),
    # a complete call, one value out of range
    fc(d, *DELIV, "--json", "summary.json:slope=5..9", "--brief", "request.md"),
]
check(
    "a FAIL anywhere gives FIX THE FAIL LINES (1) and exit 1, whatever else is open: no INCOMPLETE; a brief that is not text is not counted "
    "as a FAIL",
    all(
        code == 1 and last(out) == "FIX THE FAIL LINES (1)" and "INCOMPLETE" not in out
        for code, out in runs
    )
    and NOT_TEXT in runs[1][1].splitlines()
    and runs[1][1].count("WARN named in the brief, not delivered: ") == 6,
    runs,
)
r = BASE / "request_folder"
r.mkdir()
(r / "statement.md").write_text(
    "The limits are in limits.yaml, the scan list in lists/scans.txt. Deliver summary.json.\n"
)
(r / "limits.yaml").write_text("slope: [1.5, 2.5]\n")
(r / "lists").mkdir()
(r / "lists" / "scans.txt").write_text("a b")
code, out = fc(d, *DELIV, "--brief", str(r / "statement.md"), str(r / "limits.yaml"))
check(
    "a file that came with the request (a brief file, or a file next to one outside the workspace) is not reported as undelivered",
    code == 0 and "WARN" not in out and last(out) == allpass(1, 0, 2),
    (code, out),
)
OPTION_NOTE = "NOTE named only as an option value of a command, not compared: "
(d / "command.md").write_text(
    "Fit the line to the points:\n\n    python fit.py --source sample.npy --target estimate.npy\n\nWrite the slope to summary.json.\n"
)
(d / "command2.md").write_text((d / "command.md").read_text() + "Deliver estimate.npy.\n")
(d / "deliver.md").write_text("Deliver estimate.npy.\n")
code, out = fc(d, *DELIV, "--brief", "command.md")
check(
    "names that a request holds only as option values of a quoted command (--source sample.npy --target estimate.npy), neither delivered: "
    "no WARN, one NOTE names both, ALL PASS",
    code == 0
    and "WARN" not in out
    and OPTION_NOTE + "sample.npy, estimate.npy" in out.splitlines()
    and last(out) == allpass(1, 0, 1),
    (code, out),
)
code, out = fc(d, *DELIV, "--brief", "command2.md")
code2, out2 = fc(d, *DELIV, "--brief", "command.md", "deliver.md")
check(
    '... and with a sentence "Deliver estimate.npy." in the same file or in a second file of the request: estimate.npy is compared '
    "(WARN, INCOMPLETE names it), sample.npy stays in the NOTE",
    all(
        c == 2
        and [l for l in o.splitlines() if l.startswith("WARN")]
        == ["WARN named in the brief, not delivered: estimate.npy"]
        and OPTION_NOTE + "sample.npy" in o.splitlines()
        and last(o) == f"INCOMPLETE: {ONE}: deliver estimate.npy, {WAYS_OUT}"
        for c, o in ((code, out), (code2, out2))
    ),
    (code, out, code2, out2),
)


# ---- a required JSON file takes a --json item: its entries are compared with the request, or stated as not named -----
def open_entries(*files):
    """The last two lines of a call without a FAIL line that leaves only the entries of these required JSON files
    open: what was not compared, and the last line."""
    names = ", ".join(files)
    add = "open the request again and add --json FILE:<every entry it names for FILE, comma-separated>"
    return [
        f"NOT CHECKED entries of {names}: {add}, taken from the request and not from the file "
        "(--json FILE: if it names none)",
        f"INCOMPLETE: ENTRIES OF {len(files)} JSON FILE{'S' if len(files) > 1 else ''} NOT COMPARED WITH THE REQUEST: "
        f"{add} for {names}, or --json FILE: if it names none",
    ]


STATED = "NOTE {0}: no entries compared, stated that the request names none for it (--json {0}:)"
NONE_NAMED = "; no entries named in the request: "
CHECKED = ("--check", "python end_ok.py", "--brief", "request.md")
SLOPE = ("--json", "summary.json:slope")
d = delivery("entries")
code, out = fc(d, *REQUIRE, *CHECKED)
code2, out2 = fc(d, *REQUIRE, *CHECKED, *SLOPE)
check(
    "a correct delivery with a required JSON file, --brief and a passing --check, no --json: INCOMPLETE (exit 2) names the open item, "
    "the file and --json, and the line above it says that the list comes from the request; with --json FILE:<an entry that exists>: "
    "ALL PASS and no such line",
    code == 2
    and out.splitlines()[-2:] == open_entries("summary.json")
    and "pass" not in last(out).lower()
    and code2 == 0
    and last(out2) == allpass(1, 0, 1)
    and "NOT CHECKED" not in out2,
    (code, out, code2, out2),
)
steps = {}
for item in ("summary.json:", "summary.json"):
    code, out = fc(d, *REQUIRE, *CHECKED, "--json", item)
    steps[
        f"--json {item}: ALL PASS, the statement in a NOTE line and at the end of the last line"
    ] = (
        code == 0
        and STATED.format("summary.json") in out.splitlines()
        and last(out) == allpass(1, 0, 1) + NONE_NAMED + "summary.json"
    )
code, out = fc(d, *REQUIRE, "--brief", "request.md", "--json", "summary.json:")
steps["without a --check: INCOMPLETE keeps the statement at its end"] = (
    code == 2 and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}{NONE_NAMED}summary.json"
)
code, out = fc(
    d,
    *REQUIRE,
    "--check",
    "python end_ok.py",
    *BOTH,
    "--not-asked",
    "figure.png",
    "--json",
    "summary.json:",
)
steps["next to --not-asked: both statements end the last line"] = (
    code == 0
    and last(out) == allpass(1, 0, 2) + "; not asked: figure.png" + NONE_NAMED + "summary.json"
)
check(
    "--json FILE: (no key; FILE alone is read the same) states that the request names no entries for the file: no open item, "
    "and the statement stays visible in a NOTE line and at the end of the last line",
    all(steps.values()),
    "steps that failed: " + " | ".join(k for k, v in steps.items() if not v),
)
(d / "table.json").write_text(json.dumps({"rows": 3}))
TWO = (*REQUIRE, "table.json", *CHECKED)
code, out = fc(d, *TWO, *SLOPE)
code2, out2 = fc(d, *TWO)
code3, out3 = fc(d, *TWO, *SLOPE, "--json", "table.json:rows")
check(
    "two required JSON files: with an item for one of them INCOMPLETE, and the two lines name only the other file; with no item "
    "they name both (ENTRIES OF 2 JSON FILES); with an item for each ALL PASS",
    code == 2
    and out.splitlines()[-2:] == open_entries("table.json")
    and code2 == 2
    and out2.splitlines()[-2:] == open_entries("summary.json", "table.json")
    and code3 == 0
    and last(out3) == allpass(1, 0, 1),
    (code, out, code2, out2, code3, out3),
)
(d / "broken.json").write_text("{slope: 2")
code, out = fc(d, *REQUIRE, "absent.json", *CHECKED)
steps = {}
steps[
    "missing: the existing FAIL, and the line about entries names it too (it needs its item once it exists)"
] = (
    code == 1
    and "FAIL missing deliverable: absent.json" in out.splitlines()
    and out.splitlines()[-2:]
    == [open_entries("summary.json", "absent.json")[0], "FIX THE FAIL LINES (1)"]
)
code, out = fc(d, *REQUIRE, "x" * 300 + ".json", *CHECKED, *SLOPE)
steps[
    "a name the file system refuses: the FAIL line of --require and the line about entries, no traceback"
] = (
    code == 1
    and "Traceback" not in out
    and sum(l.startswith("FAIL --require: OSError") for l in out.splitlines()) == 1
    and out.splitlines()[-2].startswith("NOT CHECKED entries of xxx")
    and last(out) == "FIX THE FAIL LINES (1)"
)
code, out = fc(d, *REQUIRE, *CHECKED, *SLOPE, "--json", "x" * 300 + ".json:slope")
steps["an item with a name the file system refuses: one FAIL line of --json, no traceback"] = (
    code == 1
    and "Traceback" not in out
    and sum(l.startswith("FAIL --json: OSError") for l in out.splitlines()) == 1
    and last(out) == "FIX THE FAIL LINES (1)"
)
code, out = fc(d, *REQUIRE, "absent.json", *CHECKED, *SLOPE, "--json", "absent.json:slope")
steps["missing, with an item for it: its two FAIL lines, no line about entries"] = (
    code == 1 and "NOT CHECKED" not in out and last(out) == "FIX THE FAIL LINES (2)"
)
code, out = fc(d, *REQUIRE, "absent.json", *CHECKED, *SLOPE, "--json", "nowhere.json:slope")
steps["missing, with an item for another missing file: the line about entries names it"] = (
    code == 1
    and out.splitlines()[-2:] == [open_entries("absent.json")[0], "FIX THE FAIL LINES (2)"]
)
code, out = fc(d, *REQUIRE, *CHECKED, "--json", "summary.json:slope,offset")
steps["a listed entry that is missing: the existing FAIL, no line about entries"] = (
    code == 1
    and "FAIL summary.json: missing keys ['offset']" in out.splitlines()
    and "entries" not in out
    and last(out) == "FIX THE FAIL LINES (1)"
)
for item in ("broken.json:slope", "broken.json:"):
    code, out = fc(d, *REQUIRE, "broken.json", *CHECKED, *SLOPE, "--json", item)
    steps[f"does not parse, --json {item}: the existing FAIL, no line about entries"] = (
        code == 1
        and sum(l.startswith("FAIL broken.json: unreadable JSON") for l in out.splitlines()) == 1
        and "entries" not in out
        and last(out) == "FIX THE FAIL LINES (1)"
    )
code, out = fc(
    d, *REQUIRE, "broken.json", *CHECKED, *SLOPE, "--json", "broken.json:", "broken.json:slope"
)
steps["does not parse, FILE: and FILE:KEYS: a FAIL line for each item"] = (
    code == 1
    and sum(l.startswith("FAIL broken.json: unreadable JSON") for l in out.splitlines()) == 2
    and last(out) == "FIX THE FAIL LINES (2)"
)
code, out = fc(d, *REQUIRE, "broken.json", *CHECKED, *SLOPE)
steps["does not parse, no item: not read, an open item like every required JSON file"] = (
    code == 2 and out.splitlines()[-2:] == open_entries("broken.json")
)
check(
    "a required JSON file that is missing and has no item keeps its FAIL next to the line about entries; one that is missing "
    "and has an item, that lacks a listed entry, or that does not parse and has a --json item (FILE: included), keeps its "
    "FAIL and gets no line about entries; a name the file system refuses, required or in an item, ends in a FAIL line",
    all(steps.values()),
    "steps that failed: " + " | ".join(k for k, v in steps.items() if not v),
)
d = delivery("rerun_json")
(d / "fit.py").write_text(
    "import json, pathlib, sys\n"
    "pathlib.Path(sys.argv[1], 'trace.json').write_text(json.dumps({'steps': 4}))\n"
)
RERUN = ("--rerun", "python fit.py {out}", "--python", PY)
code, out = fc(d, *REQUIRE, *CHECKED, *RERUN)
code2, out2 = fc(d, *REQUIRE, *CHECKED, *RERUN, *SLOPE)
check(
    "a JSON file that only the rerun writes is not required and not an open item: the two lines name the required file alone, "
    "and with an item for that file the last line is ALL PASS",
    code == 2
    and "wrote trace.json" in out
    and out.splitlines()[-2:] == open_entries("summary.json")
    and code2 == 0
    and "wrote trace.json" in out2
    and last(out2) == allpass(1, 0, 1),
    (code, out, code2, out2),
)
(d / "bandpass.json").write_text(json.dumps({"cutoff": 3}))
code, out = fc(d, *REQUIRE, "bandpass.json", *CHECKED, *SLOPE)
code2, out2 = fc(
    d, *REQUIRE, "bandpass.json", "--brief", "request.md", *SLOPE, "--json", "bandpass.json:"
)
check(
    "a JSON file whose name holds the letters of PASS stays in its NOT CHECKED or NOTE line and out of the last line",
    code == 2
    and out.splitlines()[-2:]
    == [open_entries("bandpass.json")[0], open_entries("1 name (NOT CHECKED lines)")[1]]
    and code2 == 2
    and STATED.format("bandpass.json") in out2.splitlines()
    and "keys present" not in out2.replace("summary.json: keys present", "")
    and last(out2) == f"INCOMPLETE: {ACC}: {NO_CHECK}{NONE_NAMED}1 name (NOTE lines)",
    (code, out, code2, out2),
)
d = delivery("which_file")
(d / "inputs" / "summary.json").write_text(json.dumps({"slope": 2.0, "offset": 1.0}))
(d / "part").mkdir()
(d / "part" / "table.json").write_text(json.dumps({"rows": 3, "Hz/pixel": 60.0}))
(d / "MAP.JSON").write_text(json.dumps({"rows": 3}))
NESTED = (*REQUIRE, "part/table.json", "--nested-ok", *CHECKED, *SLOPE)
steps = {}
code, out = fc(d, *REQUIRE)
steps["without --brief and --check the open item stands after the other two"] = (
    code == 2
    and out.splitlines()[-2] == open_entries("summary.json")[0]
    and last(out).startswith(
        f"INCOMPLETE: {ACC}, {REQUEST}, ENTRIES OF 1 JSON FILE NOT COMPARED WITH THE REQUEST: "
    )
)
code, out = fc(d, *REQUIRE, *CHECKED, "--json", "inputs/summary.json:slope,offset")
steps["an item for another file of the same base name does not list the required file"] = (
    code == 2 and out.splitlines()[-2:] == open_entries("summary.json")
)
code, out = fc(d, *REQUIRE, *CHECKED, "--json", "./summary.json:slope")
steps["an item that names the file as ./FILE lists it"] = code == 0 and last(out) == allpass(
    1, 0, 1
)
code, out = fc(d, *NESTED)
steps["a required name with a folder part is an open item"] = code == 2 and out.splitlines()[
    -2:
] == open_entries("part/table.json")
ITEMS = (
    "part/table.json:rows",
    "table.json:rows",
    "./part/table.json:rows",
    f"{d}/part/table.json:rows",
    "../which_file/part/table.json:rows",
    "part/table.json:Hz/pixel=50..70",
)
for item in ITEMS:
    code, out = fc(d, *NESTED, "--json", item)
    steps[f"--json {item.replace(str(d), '<root>')} reads the required file and lists it"] = (
        code == 0 and last(out) == allpass(1, int("=" in item), 1)
    )
for name in ("./part/table.json", "../which_file/part/table.json"):
    code, out = fc(d, *REQUIRE, name, "--nested-ok", *CHECKED, *SLOPE, "--json", ITEMS[0])
    steps[f"a required {name} is listed by an item FOLDER/FILE"] = code == 0 and last(
        out
    ) == allpass(1, 0, 1)
(d / "table.json").write_text(json.dumps({"rows": 3}))
(d / "other").mkdir()
(d / "other" / "table.json").write_text(json.dumps({"rows": 3}))
code, out = fc(d, *REQUIRE, "other/table.json", *NESTED[4:], "--json", "table.json:rows")
steps["a bare item that reads a third file of that base name lists neither required file"] = (
    code == 2 and out.splitlines()[-2:] == open_entries("other/table.json", "part/table.json")
)
for item in ("summary.json:", "./summary.json:"):
    code, out = fc(d, *REQUIRE, *CHECKED, "--json", item, *SLOPE)
    steps[f"{item} next to FILE:KEYS for the same file: the keys count, no statement"] = (
        code == 0 and "no entries" not in out and last(out) == allpass(1, 0, 1)
    )
UNOPENED = ("--json", "nofolder/../summary.json:")
for where, items in (("before", (*UNOPENED, *SLOPE)), ("after", (*SLOPE, *UNOPENED))):
    code, out = fc(d, *REQUIRE, *CHECKED, *items)
    steps[f"FILE: by a path that cannot be opened keeps its FAIL line {where} FILE:KEYS"] = (
        code == 1
        and sum(l.startswith(f"FAIL {UNOPENED[1]} unreadable JSON") for l in out.splitlines()) == 1
        and last(out) == "FIX THE FAIL LINES (1)"
    )
os.symlink(d / "summary.json", d / "link.json")
os.symlink("link.json", d / "link2.json")
os.symlink(d, BASE / "which_link")
for item in (
    "link.json",
    "link2.json",
    "../which_link/summary.json",
    f"{BASE}/which_link/summary.json",
):
    code, out = fc(
        BASE / "which_link" if item.startswith("/") else d,
        *REQUIRE,
        *CHECKED,
        "--json",
        item + ":slope",
    )
    steps[
        f"--json {item.replace(str(BASE), '<tmp>')} leads through a symbolic link to the file and lists it"
    ] = code == 0 and last(out) == allpass(1, 0, 1)
code, out = fc(
    BASE / "which_link",
    *REQUIRE,
    "absent.json",
    *CHECKED,
    *SLOPE,
    "--json",
    f"{BASE}/which_link/absent.json:slope",
)
steps[
    "a missing file with an item by its path through the linked folder: no line about entries"
] = code == 1 and "NOT CHECKED" not in out and last(out) == "FIX THE FAIL LINES (2)"
(d / "end_rewrite.py").write_text(
    "import json, os\n"
    "json.dump({'slope': 2.0}, open('summary.json.new', 'w'))\n"
    "os.replace('summary.json.new', 'summary.json')\n"
    "print('PASS slope 2.0: the file written again holds the slope')\n"
)
code, out = fc(d, *REQUIRE, "--check", "python end_rewrite.py", "--brief", "request.md", *SLOPE)
steps[
    "a check command that writes the required file again as a new file: the item still lists it"
] = code == 0 and last(out) == allpass(1, 0, 1)
(d / "inputs" / "sub").mkdir()
os.symlink(d / "inputs" / "sub", d / "lnk")
code, out = fc(d, *REQUIRE, *CHECKED, "--json", "lnk/../summary.json:slope")
steps["FOLDER/../FILE through a linked folder opens another file of that base name: not listed"] = (
    code == 2 and out.splitlines()[-2:] == open_entries("summary.json")
)
for again in ("summary.json", "./summary.json", "link.json"):
    code, out = fc(d, *REQUIRE, again, *CHECKED)
    steps[f"a file required twice (the second time as {again}) is one open item"] = (
        code == 2 and out.splitlines()[-2:] == open_entries("summary.json")
    )
code, out = fc(d, *REQUIRE, "MAP.JSON", *CHECKED, *SLOPE)
steps["the suffix in capitals is a JSON file too"] = code == 2 and out.splitlines()[
    -2:
] == open_entries("MAP.JSON")
check(
    "which file a --json item lists: the file its path leads to (., .. and symbolic links resolved), not another file of that base name; "
    "the open item also without --brief and --check, for a name with a folder part, once for a file required twice, and "
    "for the suffix in capitals",
    all(steps.values()),
    "steps that failed: " + " | ".join(k for k, v in steps.items() if not v),
)
d = delivery("in_folder")
(d / "handover").mkdir()
for name in REQUIRE[1:]:
    (d / name).rename(d / "handover" / name)
steps = {}
code, out = fc(d, *REQUIRE, *CHECKED)
steps["no item: the open item"] = code == 2 and out.splitlines()[-2:] == open_entries(
    "summary.json"
)
for item in (
    "summary.json:slope",
    "handover/summary.json:slope",
    f"{d}/handover/summary.json:slope",
):
    code, out = fc(d, *REQUIRE, *CHECKED, "--json", item)
    steps[f"--json {item.replace(str(d), '<root>')} lists it"] = code == 0 and last(out) == allpass(
        1, 0, 1
    )
(d / "handover" / "protocol.json").write_text(json.dumps({"inner": 1}))
code, out = fc(d, *REQUIRE, *CHECKED, *SLOPE, "--json", "protocol.json:inner")
steps[
    "an item whose file is in the delivery folder and in the root reads the one in the delivery folder"
] = code == 0 and "PASS protocol.json: keys present (inner)" in out.splitlines()
code, out = fc(d, *REQUIRE, "absent.json", *CHECKED, *SLOPE, "--json", "absent.json:slope")
steps["a missing required name with an item for it: no line about entries"] = (
    code == 1 and "NOT CHECKED" not in out and last(out) == "FIX THE FAIL LINES (2)"
)
check(
    "a delivery in a folder below the root: the required JSON file is listed by its bare name, by its path from the root "
    "and by its absolute path; names are looked up in the delivery folder first",
    all(steps.values()),
    "steps that failed: " + " | ".join(k for k, v in steps.items() if not v),
)
d = delivery("entry_names")
(d / "both.json").write_text(
    json.dumps(
        {"a/b": 1.0, "a": {"b": 2.0, "x/y": 5.0, "n": None}, "a/d": 3.0, "x/y": 4.0, "a/n": 7.0}
    )
)
(d / "number.json").write_text("5")
steps = {}
for item, line in (
    ("both.json:a/b=1.5..2.5", "PASS both.json: a/b = 2 (expected 1.5..2.5)"),
    ("both.json:a/d=2.5..3.5", "PASS both.json: a/d = 3 (expected 2.5..3.5)"),
    ("both.json:x/y=3.5..4.5", "PASS both.json: x/y = 4 (expected 3.5..4.5)"),
    ("both.json:a/x/y", "FAIL both.json: missing keys ['a/x/y']"),
    ("both.json:a/n=6..8", "FAIL both.json: a/n is not a number ('None')"),
    ("number.json:a/b", "FAIL number.json: missing keys ['a/b']"),
):
    code, out = fc(d, *REQUIRE, *CHECKED, *SLOPE, "--json", item)
    steps[f"--json {item}: {line}"] = (
        code == int(line.startswith("FAIL")) and line in out.splitlines() and "Traceback" not in out
    )
check(
    "an entry name that holds /: the path into the file where the file has it (also when it has the name as written, also "
    "when the path ends at null), else the name as written at the top level and not below it; a file that holds a number "
    "has no entries",
    all(steps.values()),
    "steps that failed: " + " | ".join(k for k, v in steps.items() if not v),
)
code, out = fc(d, "--help")
check(
    "--help: the example call carries a --json item, the last lines name the open item of a required JSON file without one, "
    "--json asks for an item per required JSON file and gives the form that states that the request names no entries",
    code == 0
    and "--json summary.json:slope,intercept" in out
    and "ENTRIES OF <k> JSON FILES NOT COMPARED WITH THE REQUEST" in out
    and "for EVERY required JSON file: the entries the request names for it" in out
    and "FILE: states that the request" in out,
    out,
)

# the names in a request, one form per row: (text, the names the check must take from it; none of them exists[, the
# names it must list in the NOTE as option values of a command])
FORMS = [
    ('"curve.npy",', ["curve.npy"]),
    ("- curve.npy", ["curve.npy"]),
    ("(curve.npy)", ["curve.npy"]),
    ("see https://example.org/docs/guide.pdf or www.example.org/guide.pdf for the format", []),
    ("numpy 2.2.1, release v1.4.0 and section 3.2.1.", []),
    ("np.save, scipy.optimize.curve_fit, 3.5 mm, e.g. and i.e. at 9 a.m.", []),
    ("output: curve.npy", ["curve.npy"]),
    ('"chart": "figure.png"', ["figure.png"]),
    ("outputs: [curve.npy, figure.png]", ["curve.npy", "figure.png"]),
    ("outputs: [curve.npy,figure.png]", ["curve.npy", "figure.png"]),
    ('{"outputs":["curve.npy","figure.png"],"points":4}', ["curve.npy", "figure.png"]),
    ('{"guide":"https://example.org/guide.pdf","out":"curve.npy"}', ["curve.npy"]),
    (
        r'{"statement": "Fit the line.\nDeliver curve.npy\nand \"figure.png\"."}',
        ["curve.npy", "figure.png"],
    ),
    ("Write the result to `curve.npy`.", ["curve.npy"]),
    ("Deliver a figure (figure.png).", ["figure.png"]),
    ("Deliver **curve.npy**. Is curve.npy there?", ["curve.npy"]),
    ("a table (table.csv), a map (vol.nii.gz).", ["table.csv", "vol.nii.gz"]),
    (
        f"Deliver {chr(0x201C)}curve.npy{chr(0x201D)} and {chr(0x2018)}figure.png{chr(0x2019)}.",
        ["curve.npy", "figure.png"],
    ),
    ("python fit.py --out=curve.npy, then --range curve.npy:5:9", ["fit.py"], ["curve.npy"]),
    ("see [the map](maps/curve.npy) and ![plot](figure.png)", ["maps/curve.npy", "figure.png"]),
    (
        "write /no_such_folder_xyz/curve.npy and {out}/figure.png",
        ["/no_such_folder_xyz/curve.npy", "figure.png"],
    ),
    (
        "files like sub-*_vol.nii.gz, *_vol.nii.gz, *.json, {name}.json, <id>_vol.npy and out_{i}.npy",
        [],
    ),
    ("--source <volume.npy> --target <result.npy>", []),
    (
        "usage: fit.py --source <volume.npy> [--mask <mask.npy>] [--target <result.npy>].",
        ["fit.py"],
    ),
    ("write <path to result.npy>, then <out>/figure.png", ["figure.png"]),
    (
        "python fit.py --source sample.npy --target=estimate.npy [-m mask.npy]",
        ["fit.py"],
        ["sample.npy", "estimate.npy", "mask.npy"],
    ),
    (
        '{"invocation": ["python", "fit.py", "--source", "sample.npy"], "outputs": ["estimate.npy"]}',
        ["fit.py", "estimate.npy"],
        ["sample.npy"],
    ),
    (
        "Use --verbose. curve.npy is what fit.py --verbose curve.npy writes.",
        ["curve.npy", "fit.py"],
    ),
]
t = BASE / "forms"
t.mkdir()
(t / "notes.md").write_text("notes")
wrong = []
for i, (text, want, *values) in enumerate(FORMS):
    (t / f"form_{i}.txt").write_text(text + "\n", encoding="utf-8")
    code, out = fc(t, "--require", "notes.md", "--brief", f"form_{i}.txt")
    got = [
        l.split(": ", 1)[1]
        for l in out.splitlines()
        if l.startswith("WARN named in the brief, not delivered: ")
    ]
    noted = [
        n
        for l in out.splitlines()
        if l.startswith(OPTION_NOTE)
        for n in l[len(OPTION_NOTE) :].split(", ")
    ]
    # exit 2: INCOMPLETE, these calls pass no --check
    if code != 2 or got != want or noted != (values[0] if values else []):
        wrong.append((text, code, got, noted))
check(
    f"--brief takes the file names from {len(FORMS)} forms of prose, JSON and YAML (quotes, lists, values, brackets, sentence ends), "
    "takes no URL, version number, pattern or <placeholder> for a name, and lists a name that is only an option value of a command in a NOTE",
    not wrong,
    wrong,
)
d = project("repeat")
(d / "README.md").unlink()
code, out = fc(d, "--require", "README.md", "--require", "run.py", "--require", "result.json")
check(
    "a repeated --require keeps every name",
    code == 1 and "missing deliverable: README.md" in out,
    (code, out),
)
d = project("quoted")
(d / "final report.md").write_text("report")
code, out = fc(
    d,
    "--require",
    " ".join(REQ),
    "--rerun",
    CMD,
    "--inputs",
    "inputs",
    "--expect",
    "result.json README.md",
    "--python",
    PY,
    "--json",
    "result.json:method result.json:n=1..5",
)
check(
    "one quoted argument with several names counts as several (--require, --expect, --json)",
    code == 1
    and "PASS all 3 required deliverables" in out
    and "did not write ['README.md']" in out
    and "PASS result.json" in out
    and "missing" not in out.replace("did not write", ""),
    (code, out),
)
code, out = fc(
    d,
    "--require",
    "final report.md",
    "run.py result.json",
    "--json",
    "result.json:method, limitations",
)
check(
    "... a delivered name that holds a blank stays one name, and so does a key list with a blank after the comma",
    inc(code, out)
    and "PASS all 3 required deliverables" in out
    and "final report.md" in out
    and "FAIL" not in out,
    (code, out),
)

# ---- arrays -----------------------------------------------------------------------------------------------------------
if np is None:
    print(
        "SKIPPED array cases (--range, NOT CHECKED range, array comparison): numpy is not installed"
    )
else:
    d = project("range")
    np.save(d / "md.npy", np.full((4, 4), 0.8))
    np.savez(d / "maps.npz", mask=np.ones((8, 8)), value=np.full((8, 8), 7.0))
    np.savez(d / "one.npz", value=np.full((8, 8), 7.0))
    np.save(d / "img.npy", np.full((8, 8), 3 + 4j))
    np.save(d / "empty.npy", np.zeros((4, 4)))
    code, out = fc(d, "--require", *REQ, "--range", "md.npy:0.0001:0.004")
    check(
        "--range catches a unit error (x1000)",
        code == 1 and "FAIL median of md.npy = 0.8" in out,
        (code, out),
    )
    (d / "request.md").write_text("Run run.py on inputs/data.txt. Deliver result.json.\n")
    code, out = fc(d, "--require", *REQ, *ENTRIES, "--range", "md.npy:0.1:3", *BR)
    check(
        "--range in range keeps its PASS line and is a unit-and-scale value, not a check of accuracy: INCOMPLETE (exit 2), no PASS in the last line",
        code == 2
        and "PASS median of md.npy = 0.8" in out
        and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}" + VALUES.format("1 value"),
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, *ENTRIES, "--range", "md.npy:0.1:3")
    check(
        "... and without --brief the last line names both open items (exit 2)",
        code == 2
        and "ALL PASS" not in out
        and last(out)
        == f"INCOMPLETE: {ACC}, {REQUEST}: {NO_CHECK}" + VALUES.format("1 value") + f"; {NO_BRIEF}",
        (code, out),
    )
    (d / "end_pass.py").write_text(
        "print('PASS refit of 16 voxels: median difference 0.4 % (limit 5 %)')\n"
    )
    code, out = fc(
        d,
        "--require",
        *REQ,
        *ENTRIES,
        "--range",
        "md.npy:0.1:3",
        "--check",
        "python end_pass.py",
        *BR,
    )
    check(
        "... and next to a passing --check: ALL PASS (1 check command, 1 unit-and-scale value; ...)",
        code == 0 and last(out) == allpass(1, 1, 1),
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, "--range", "maps.npz:5:9")
    check(
        "--range on an .npz with several arrays fails and lists the names",
        code == 1 and "mask, value" in out and "FILE:ARRAY:LOW:HIGH" in out,
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, *ENTRIES, "--range", "maps.npz:value:5:9")
    check(
        "--range FILE:ARRAY:LOW:HIGH reads the named array",
        inc(code, out) and "median of maps.npz:value = 7" in out,
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, "--range", "maps.npz:no_such_array:5:9")
    check(
        "--range with an array name the file does not hold is a FAIL that lists the names",
        code == 1 and "mask, value" in out,
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, *ENTRIES, "--range", "one.npz:5:9")
    check(
        "--range on an .npz with one array needs no name",
        inc(code, out) and " = 7 " in out,
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, *ENTRIES, "--range", "img.npy:4.9:5.1")
    check(
        "--range on a complex image uses the magnitude",
        inc(code, out) and "Warning" not in out and "median of img.npy = 5 " in out,
        (code, out),
    )
    for spec in ("img.npy", "img.npy:low:high", "img.npy:5:4"):
        code, out = fc(d, "--require", *REQ, "--range", spec)
        check(
            f"--range {spec} (malformed) is a FAIL line, not a traceback",
            code == 1 and "FILE:LOW:HIGH" in out and "Traceback" not in out,
            (code, out),
        )
    code, out = fc(d, "--require", *REQ, "--range", "empty.npy:0:1")
    check(
        "--range on an array without a finite non-zero value fails",
        code == 1 and "no finite non-zero value" in out,
        (code, out),
    )
    code, out = fc(
        d, "--require", *REQ, "--range", "md.npy:0.0001:0.004", "--range", "img.npy:4.9:5.1"
    )
    check(
        "a repeated --range keeps every item",
        code == 1 and "FAIL median of md.npy" in out and "PASS median of img.npy" in out,
        (code, out),
    )
    code, out = fc(
        d,
        "--require",
        *REQ,
        *ENTRIES,
        "--range",
        "md.npy:0.1:3 img.npy:4.9:5.1 maps.npz:value:5:9",
        *BR,
    )
    check(
        "one quoted --range argument with several specs counts as several",
        code == 2
        and "PASS median of md.npy" in out
        and "PASS median of img.npy" in out
        and last(out) == f"INCOMPLETE: {ACC}: {NO_CHECK}" + VALUES.format("3 values"),
        (code, out),
    )
    code, out = fc(
        d,
        "--require",
        *REQ,
        *ENTRIES,
        "--range",
        "img.npy:4.9:5.1",
        "--python",
        PY,
        flags=("-B", "-S"),
    )
    check(
        "--range reads the array through --python when the checking interpreter has no numpy",
        inc(code, out) and "median of img.npy = 5 " in out,
        (code, out),
    )
    code, out = fc(d, "--require", *REQ, "md.npy", "maps.npz", *ENTRIES, "--range", "md.npy:0.1:3")
    check(
        "a required array file without --range prints NOT CHECKED range, one with it does not",
        inc(code, out)
        and "NOT CHECKED range maps.npz" in out
        and "NOT CHECKED range md.npy" not in out,
        (code, out),
    )
    NPENTRY = """import argparse, pathlib, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('--input'); ap.add_argument('--outdir'); a = ap.parse_args()
out = pathlib.Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
np.save(out / 'map_a.npy', np.full((4, 4), 3.0)); np.savez(out / 'maps.npz', map_a=np.full((4, 4), 3.0), mask=np.ones((4, 4), bool))
"""
    d = project("array_compare", entry=NPENTRY)
    arr = np.full((4, 4), 3.0)
    arr[1, 2] = 3.3
    np.save(d / "map_a.npy", arr)
    np.savez(d / "maps.npz", map_a=np.full((4, 4), 3.0), mask=np.ones((4, 4), bool))
    args = ("--require", *REQ, *ENTRIES, "--rerun", CMD, "--inputs", "inputs", "--python", PY)
    code, out = fc(d, *args)
    check(
        "a delivered array that differs from the rerun is a WARN with the first index, both values and the largest difference",
        inc(code, out)
        and "WARN delivered map_a.npy differs from the rerun: first difference index [1, 2]: 3.3 delivered, 3 rerun; "
        "largest relative difference 0.1"
        in out
        and "equal to the rerun (1): maps.npz" in out,
        (code, out),
    )
    code, out = fc(d, *args, "--rtol", "0.025")
    check(
        "... and a FAIL with --rtol below it",
        code == 1 and "FAIL delivered map_a.npy" in out,
        (code, out),
    )
    np.save(d / "map_a.npy", np.full((2, 2), 3.0))
    code, out = fc(d, *args)
    check(
        "... and a shape that differs is named",
        "shape [2, 2] delivered, [4, 4] rerun" in out,
        (code, out),
    )
    code, out = fc(
        d,
        "--require",
        *REQ,
        "--rerun",
        "python run.py --input {inputs}/data.txt --outdir {out}",
        "--inputs",
        "inputs",
        "--python",
        PY,
        flags=("-B", "-S"),
    )
    check(
        "arrays are compared through --python when the checking interpreter has no numpy",
        "shape [2, 2] delivered, [4, 4] rerun" in out,
        (code, out),
    )

# ---- check_deliverables.py ---------------------------------------------------------------------------------------------
CD = str(SCRIPTS / "check_deliverables.py")
d = project("spec")
(d / "spec.json").write_text(
    json.dumps(
        {
            "files": ["run.py", "result.json"],
            "json": {"result.json": {"required_paths": ["method", "limitations/0"]}},
        }
    )
)
r = subprocess.run([PY, "-B", CD, "spec.json"], capture_output=True, text=True, cwd=d)
check(
    "check_deliverables.py: files and key paths that match the spec pass",
    r.returncode == 0 and "deliverables match spec" in r.stdout,
    r.stdout + r.stderr,
)
(d / "spec.json").write_text(
    json.dumps({"files": ["maps.npz"], "json": {"result.json": {"required_paths": ["t1/median"]}}})
)
r = subprocess.run([PY, "-B", CD, "spec.json"], capture_output=True, text=True, cwd=d)
check(
    "check_deliverables.py: a missing file and a missing key path are named, exit 1",
    r.returncode == 1
    and "missing file maps.npz" in r.stdout
    and "missing key path t1/median" in r.stdout,
    r.stdout + r.stderr,
)
r = subprocess.run([PY, "-B", CD, "--help"], capture_output=True, text=True, cwd=d)
check(
    "check_deliverables.py --help prints the manual instead of a traceback",
    r.returncode == 0 and "spec.json example" in r.stdout and "Traceback" not in r.stderr,
    r.stdout + r.stderr,
)

shutil.rmtree(BASE, ignore_errors=True)
print("finish_check: " + ("all tests passed" if not fails else f"{len(fails)} FAILED"))
sys.exit(1 if fails else 0)
