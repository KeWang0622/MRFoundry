"""Tests for inline_helpers.py: python test_inline_helpers.py [folder that holds another inline_helpers.py]
Copied helpers must run in a clean folder without the skill on sys.path; --into keeps one block per module; every
name that the copied code reads comes with it, or the call stops."""

import ast
import builtins
import contextlib
import io
import math
import subprocess
import symtable
import sys
import tempfile
import warnings
from pathlib import Path

try:
    import numpy  # noqa: F401
except ImportError:
    numpy = None

SCRIPTS = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent).resolve()
sys.path.insert(0, str(SCRIPTS))
import inline_helpers as ih  # noqa: E402

MOD = '''"""toy module"""
import math
SCALE = 2.0
OFFSET = SCALE + 1.0

def _sq(x):
    return x * x

def area(r):
    """Uses a private helper and two constants."""
    return math.pi * _sq(r) * SCALE + OFFSET

def unused():
    return 0

if __name__ == "__main__":
    print("module main")
'''
BLOCK = '''# >>> MRFoundry helpers
# Copied unchanged from MRFoundry toy.py (tested there): area
import math
SCALE = 2.0
OFFSET = SCALE + 1.0

def _sq(x):
    return x * x

def area(r):
    """Uses a private helper and two constants."""
    return math.pi * _sq(r) * SCALE + OFFSET

# <<< MRFoundry helpers
'''
ENTRY = '''#!/usr/bin/env python3
"""entrypoint"""
import sys

def main():
    print(round(area(float(sys.argv[1])), 6))

if __name__ == "__main__":
    main()
'''
A = '''"""module a"""
import math
SCALE = 2.0
def _half(x):
    return x / 2
def fa(x):
    return math.sqrt(_half(x)) * SCALE
def fa2(x):
    return x + SCALE
def shared(x):
    return x + 1
def same(x):
    return x
'''
B = '''"""module b"""
import math
def fb(x):
    return math.floor(x)
def shared(x):
    return x - 1
def same(x):
    return x
'''
ENTRY2 = '''"""entry"""
import sys

def main():
    print(fa(8.0), fb(2.5), fa2(1.0))

if __name__ == "__main__":
    main()
'''
C = '''"""module c"""
import bz2 as packer
LOW, (MID, HIGH) = 1.0, (2.0, 3.0)

class _Unset(float):
    """A default that scaled() can tell from the same number given by the caller."""

def _unset(defaults):
    return tuple(_Unset(d) for d in defaults)

def _twice(x):
    return 2 * x

def _half(x):
    return x / 2

JOBS = {"twice": _twice, "half": _half}
FIRST = JOBS["twice"]

def job(name, x):
    return (JOBS.get(name) or FIRST)(x)

def scaled(x, gain=2.0):
    return x * gain, isinstance(gain, _Unset)

scaled.__defaults__ = _unset(scaled.__defaults__)

def spread():
    return HIGH - LOW

for _i in range(3):
    pass
try:
    import zlib as packer
except ImportError:
    packer = None
STEP = 1
STEP += 1

def _kernel(x):
    return x

if HIGH > 2:
    def _kernel(x):
        return -x

def last_index():
    return _i

def packed(data):
    return packer.compress(data)

def stepped(x):
    return x + STEP

def filtered(x):
    return _kernel(x)

if __name__ == "__main__":
    LOW = 0.0
'''
D = '''"""module d"""
from math import *

_parts = [1, 2, 3]
TOTAL = sum(_parts)
del _parts
TABLE = {}
TABLE["a"], TABLE["b"] = 1, 2
SIZE = (HALF := 4) * 2

def set_mode(m):
    global _MODE
    _MODE = m

def mode():
    return _MODE

def hyp(a, b):
    return sqrt(a * a + b * b)

def total():
    return TOTAL

def text(x):
    try:
        return unicode(x)
    except NameError:
        return str(x)

def table():
    return sorted(TABLE)

def half():
    return HALF
'''
SCALED = "def scaled(x, gain=2.0):\n    return x * gain, isinstance(gain, _Unset)\n"
fails = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("" if ok else f"   [{str(detail)[-300:]!r}]"))
    if not ok:
        fails.append(name)


def call(*argv):
    """(exit status, printed text) of inline_helpers.main(argv); a message of SystemExit counts as status 1,
    another error as its name."""
    printed = io.StringIO()
    try:
        with contextlib.redirect_stdout(printed):
            status = ih.main([str(a) for a in argv]) or 0
    except SystemExit as e:
        status = e.code if isinstance(e.code, int) else 1
    except Exception as e:  # noqa: BLE001
        status = f"{type(e).__name__}: {e}"
    return status, printed.getvalue()


def runs(path, *args):
    """(exit status, output) of the file run alone in an empty folder."""
    with tempfile.TemporaryDirectory() as clean:
        (Path(clean) / "run.py").write_text(Path(path).read_text())
        r = subprocess.run(
            [sys.executable, "-B", "run.py", *args], cwd=clean, capture_output=True, text=True
        )
        return r.returncode, (r.stdout + r.stderr).strip()


def refusal(module, name):
    """The message with which collect() stops for one name of a module; '' when it returns a block."""
    try:
        ih.collect(str(module), [name])
    except SystemExit as e:
        return str(e.code)
    return ""


def unbound(text):
    """The global names that the code of text reads and text does not define at top level (builtins and names
    like __file__ left out); found in the symbol tables, nothing is run."""
    top = symtable.symtable(text, "entrypoint", "exec")
    defined = {s.get_name() for s in top.get_symbols() if s.is_assigned() or s.is_imported()}
    read, tables = set(), [top]
    while tables:
        table = tables.pop()
        read |= {s.get_name() for s in table.get_symbols() if s.is_referenced() and s.is_global()}
        tables += table.get_children()
    return sorted(
        n
        for n in read - defined
        if not hasattr(builtins, n) and not (n.startswith("__") and n.endswith("__"))
    )


with tempfile.TemporaryDirectory() as d:
    d = Path(d)
    (d / "toy.py").write_text(MOD)
    (d / "a.py").write_text(A)
    (d / "b.py").write_text(B)
    # ---- one module ----
    check(
        "the block of a function: the imports of its module, the constants and the helper it uses, the function",
        ih.collect(str(d / "toy.py"), ["area"]) == BLOCK,
    )
    e = d / "run.py"
    e.write_text(ENTRY)
    line = f"inserted {len(BLOCK.splitlines())} lines into {e} (blocks: toy.py)\n"
    rc, said = call(d / "toy.py", "area", "--into", e)
    check(
        "--into prints one line: the lines of the block, the file and the module of each block in it",
        rc == 0 and said == line,
        (rc, said),
    )
    code, out = runs(e, "1.5")
    check(
        "transitive helpers and constants are copied; the file runs in a clean folder",
        code == 0 and abs(float(out or "nan") - (math.pi * 2.25 * 2 + 3)) < 1e-6,
        (code, out),
    )
    text = e.read_text()
    check(
        "only what the named function needs is copied, in one block",
        "def unused" not in text and "module main" not in text and text.count(ih.START) == 1,
    )
    rc, said = call(d / "toy.py", "area", "--into", e)
    check(
        "a second call for the same module replaces its block",
        e.read_text().count(ih.START) == 1
        and e.read_text().count("def area(") == 1
        and (rc, said) == (0, line),
        (rc, said),
    )
    # ---- two modules in one entrypoint ----
    e = d / "run2.py"
    e.write_text(ENTRY2)
    call(d / "a.py", "fa", "fa2", "--into", e)
    rc, said = call(d / "b.py", "fb", "--into", e)
    code, out = runs(e)
    check(
        "helpers of two modules in one entrypoint: both blocks stay and the file runs",
        rc == 0
        and said.endswith(f" into {e} (blocks: a.py, b.py)\n")
        and code == 0
        and out.split() == ["4.0", "2", "3.0"]
        and e.read_text().count(ih.START) == 2,
        (rc, said, code, out[-120:]),
    )
    call(d / "a.py", "fa2", "--into", e)
    text = e.read_text()
    check(
        "a second call for the first module replaces only that block (the other module keeps its block)",
        text.count(ih.START) == 2
        and "def fb(" in text
        and "def fa2(" in text
        and "def fa(" not in text,
        text.count(ih.START),
    )
    call(d / "a.py", "fa", "fa2", "--into", e)
    before = e.read_text()
    ok1 = call(d / "b.py", "fb", "shared", "--into", e)[0] == 0
    middle = e.read_text()
    rc, said = call(d / "a.py", "fa", "fa2", "shared", "--into", e)
    check(
        "a name that two modules define with other code stops the call (exit 1) and leaves the file as it was",
        ok1 and rc == 1 and said == "" and e.read_text() == middle and middle != before,
        (rc, said),
    )
    rc1 = call(d / "a.py", "fa", "fa2", "same", "--into", e)[0]
    rc2 = call(d / "b.py", "fb", "shared", "same", "--into", e)[0]
    check(
        "a name that two modules define with the same code is accepted",
        rc1 == 0 and rc2 == 0 and runs(e)[0] == 0,
        (rc1, rc2),
    )
    e = d / "run3.py"
    e.write_text(ENTRY2.replace("def main():", "def fa(x):\n    return 0.0\n\ndef main():"))
    before = e.read_text()
    rc, said = call(d / "a.py", "fa", "--into", e)
    check(
        "a helper name that the entrypoint itself defines with other code stops the call and leaves the file as it was",
        rc == 1 and said == "" and e.read_text() == before,
        (rc, said),
    )
    e = d / "run4.py"
    e.write_text(
        "import sys\n\n# >>> MRFoundry helpers\n# Copied unchanged from MRFoundry a.py (tested there): fa\nimport math\nSCALE = 2.0\n\n"
        "def _half(x):\n    return x / 2\n\ndef fa(x):\n    return math.sqrt(_half(x)) * SCALE\n\n# <<< MRFoundry helpers\n\nprint(fa(8.0), fb(2.5))\n"
    )
    call(d / "b.py", "fb", "--into", e)
    code, out = runs(e)
    check(
        "a block that the file holds before the first call is kept when another module is added",
        code == 0 and out.split() == ["4.0", "2"],
        (code, out[-120:]),
    )
    e = d / "run5.py"
    e.write_text(BLOCK + "\nprint(area(1.0)\n")
    before = e.read_text()
    rc, said = call(d / "toy.py", "area", "unused", "--into", e)
    check(
        "an entrypoint that does not parse is left as it was, with a message instead of a traceback",
        rc == 1 and said == "" and e.read_text() == before,
        (rc, said),
    )
    # ---- what a function needs beyond functions and plain constants ----
    (d / "c.py").write_text(C)
    for name, printed, expected, rule in (
        (
            "scaled",
            "scaled(1.5), scaled(1.5, 2.0)",
            "(3.0, True) (3.0, False)",
            "an assignment to an attribute of a copied function comes with it and with the function it calls: the "
            "copy tells a default from the same number given by the caller",
        ),
        (
            "spread",
            "spread()",
            "2.0",
            "the names of a tuple assignment come with the function that reads one, also when the module binds "
            "one again where it runs as a script (if __name__ == '__main__')",
        ),
        (
            "job",
            "job('half', 3.0), job('', 3.0)",
            "1.5 6.0",
            "a constant that names functions, and a constant that reads it, bring them and stand below them",
        ),
    ):
        e = d / f"run_{name}.py"
        e.write_text(f"print({printed})\n")
        rc, said = call(d / "c.py", name, "--into", e)
        code, out = runs(e)
        check(rule, rc == 0 and code == 0 and out == expected, (rc, code, out[-200:]))
    e = d / "run6.py"
    needs = {"last_index": "_i", "packed": "packer", "stepped": "STEP", "filtered": "_kernel"}
    stops = {name: refusal(d / "c.py", name) for name in needs}
    rc = call(d / "c.py", "last_index", "--into", e)[0]
    check(
        "a function that reads a name bound by a for loop, by an import and again inside try, by an assignment and "
        "an augmented assignment, or by a def and again under if, stops the call (exit 1, nothing written) with a "
        "message that names the function and the name",
        all(f"{name} needs {needs[name]}," in stops[name] for name in needs)
        and rc == 1
        and not e.exists(),
        (stops, rc),
    )
    (d / "d.py").write_text(D)
    got = []
    for names, printed in (
        ("hyp", "hyp(3, 4)"),
        ("set_mode mode", "set_mode('fast'), mode()"),
        ("total", "total()"),
        ("text", "text(3)"),
        ("table", "table()"),
        ("half", "half()"),
    ):
        e = d / f"run_{names.split()[0]}.py"
        e.write_text(f"print({printed})\n")
        got.append((call(d / "d.py", *names.split(), "--into", e)[0], *runs(e)))
    check(
        "no stop for a name that no top-level statement binds: a function that reads a name of a star import, a "
        "global that another function sets, a constant made from a temporary that the module deletes, or a name "
        "left unbound on purpose runs in the copy as in the module; T[key] = value in a tuple assignment does not "
        "take the place of T = {} (the assignments to keys are not copied); a name that := binds inside an "
        "assignment comes with that assignment",
        got == [(0, 0, x) for x in ("5.0", "None fast", "6", "3", "[]", "4")],
        got,
    )
    other = SCALED.replace("x * gain", "gain * x")
    left = []
    for own in (SCALED, other + "\nscaled.__defaults__ = _unset(scaled.__defaults__)\n"):
        e.write_text(own)
        left.append((*call(d / "c.py", "scaled", "--into", e), e.read_text() == own))
    check(
        "an entrypoint that defines the function with the same code and no assignment to its attribute, or with "
        "other code and the same assignment, stops the call and stays as it was",
        left == [(1, "", True)] * 2,
        left,
    )

# ---- the helper modules installed here: what a copied function reads comes with it ----
skills = SCRIPTS.parent.parent
tried, lost = 0, []
with tempfile.TemporaryDirectory() as d:
    for module in sorted(
        p for p in skills.glob("*/scripts/*.py") if not p.name.startswith("test_")
    ):
        for node in ast.parse(module.read_text()).body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and not node.name.startswith("_"):
                tried += 1
                e = Path(d) / f"{tried}.py"
                rc = call(module, node.name, "--into", e)[0]
                names = unbound(e.read_text()) if rc == 0 else f"exit {rc}"
                if names:
                    lost.append(f"{module.name} {node.name}: {names}")
check(
    f"each of the {tried} public functions and classes of the helper modules installed here, copied alone into an "
    "empty file, finds every global name it reads in that file (read from the symbol tables, not run)",
    tried and not lost,
    lost[:6],
)

# ---- real MRFoundry modules: GRAPPA from a sampling mask and the fat-water fit, copied into standalone code ----
rec = next(iter(sorted(skills.glob("*/scripts/mrfoundry_rawrecon.py"))), None)
fw = next(iter(sorted(skills.glob("*/scripts/fatwater_lib.py"))), None)
if rec is None or fw is None or numpy is None:
    print(
        "SKIPPED blocks of mrfoundry_rawrecon.py and fatwater_lib.py: "
        + (
            "numpy is not installed"
            if rec and fw
            else "the modules are not installed next to this skill"
        )
    )
else:
    block = ih.collect(str(rec), ["grappa_from_mask", "ifft2c"])
    ns = {}
    exec(compile(block, "block", "exec"), ns)
    check(
        "mrfoundry_rawrecon.py: grappa_from_mask comes with sampling_pattern, grappa_2d and its imports",
        "def sampling_pattern" in block
        and "def grappa_2d" in block
        and "import numpy as np" in block
        and callable(ns["grappa_from_mask"]),
    )
    b2 = ih.collect(str(fw), ["fit_fat_water", "FAT_AMPLITUDES", "FAT_PPM_REL_WATER"])
    ns2 = {}
    exec(compile(b2, "b2", "exec"), ns2)
    check(
        "fatwater_lib.py: fit_fat_water comes with its constants and private helpers",
        len(ns2["FAT_AMPLITUDES"]) == 6 and callable(ns2["fit_fat_water"]) and "_smooth" in ns2,
    )
if numpy is None:
    print("SKIPPED the block of study_stats.py: numpy is not installed")
else:
    calls = "GIVEN = lambda y: (icc(y, '3,1'), icc(y, form='3,1'))\nLEFT_OUT = lambda y: icc(y)\n"
    ns3 = {}
    exec(
        compile(ih.collect(str(SCRIPTS / "study_stats.py"), ["icc"]) + calls, "block", "exec"), ns3
    )

    def warned(fn):
        """How many warnings about a call without form fn gives for a table of 4 subjects and 2 sessions."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fn([[1.0, 2.0], [2.0, 3.5], [3.0, 3.0], [4.0, 5.5]])
        return sum("without form" in str(w.message) for w in caught)

    check(
        "study_stats.py: the copied icc warns about a call without form and about no call that passes form, "
        "also when the call stands in the file of the copy and passes the form of the default",
        warned(ns3["GIVEN"]) == 0 and warned(ns3["LEFT_OUT"]) == 1,
        (warned(ns3["GIVEN"]), warned(ns3["LEFT_OUT"])),
    )
print("inline_helpers: " + ("all tests passed" if not fails else f"{len(fails)} FAILED"))
sys.exit(1 if fails else 0)
