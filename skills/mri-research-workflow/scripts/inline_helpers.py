#!/usr/bin/env python3
"""Copy tested MRFoundry helper functions into a standalone entrypoint (standard library only).

Tasks often require ONE self-contained script. Copy the tested helpers instead of retyping them (retyped copies
carry silent bugs: a wrong acceleration factor, a conjugated covariance):

  python inline_helpers.py MODULE.py func1 func2 [CONSTANT ...] --into my_entrypoint.py
  python inline_helpers.py MODULE.py func1 ... > helpers_block.py      (print instead)

The block contains the module's imports, the module-level constants the functions use and the functions with
every helper they call (transitively), between '# >>> MRFoundry helpers' and '# <<< MRFoundry helpers'.
With --into the entrypoint keeps ONE BLOCK PER MODULE, so call it once per module with every name you need from it:
a call for a module that already has a block replaces that block, a call for another module adds a block below the
last one, and the first block goes after the last top-level import of the file. A name that the entrypoint or the
block of another module defines with other code stops the call (exit 1, file unchanged): the later definition
would replace the first without notice. A function that needs a name which the module binds with a statement that
is not copied (a for, with, try or if statement, NAME += value) stops the call too: import the module instead.
Run the entrypoint once from a clean folder afterwards (finish_check.py --rerun does this).
"""

import ast
import re
import symtable
import sys
from pathlib import Path

START, END = "# >>> MRFoundry helpers", "# <<< MRFoundry helpers"
BLOCK_RE = re.compile(
    r"^# >>> MRFoundry helpers[^\n]*\n.*?^# <<< MRFoundry helpers[^\n]*$", re.S | re.M
)
HEAD_RE = re.compile(r"^# Copied unchanged from MRFoundry (\S+) \(tested there\)", re.M)


def _names(node):
    return {n.id for n in ast.walk(node) if isinstance(n, ast.Name)}


def _stored(target):
    """The names that an assignment target binds: NAME and the names of a tuple or list, not T of T[key] or T.x."""
    return {
        n.id for n in ast.walk(target) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
    }


def _globals_read(code):
    """The names that code, one top-level statement, reads from the namespace of its module."""
    names, todo = set(), [symtable.symtable(code, "<helper>", "exec")]
    while todo:
        table = todo.pop()
        names |= {
            s.get_name()
            for s in table.get_symbols()
            if s.is_referenced() and s.is_global() and not s.is_local()
        }
        todo += table.get_children()
    return names


def _binds(code):
    """The names that code, one top-level statement, binds in the namespace of its module."""
    top = symtable.symtable(code, "<helper>", "exec")
    return {s.get_name() for s in top.get_symbols() if s.is_assigned() or s.is_imported()}


def collect(module_path, names):
    src = Path(module_path).read_text()
    tree = ast.parse(src)
    lines = src.splitlines()

    def seg(node):
        first = (
            node.decorator_list[0].lineno if getattr(node, "decorator_list", None) else node.lineno
        )
        return "\n".join(lines[first - 1 : node.end_lineno])

    defs, consts, attrs, imports, other = {}, {}, {}, [], set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            defs[node.name] = node
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            imports.append(node)
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            for t in targets:
                if isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name):
                    # f.__defaults__ = ...: copied with f
                    attrs.setdefault(t.value.id, []).append(node)
                consts.update((name, node) for name in _stored(t))
            # NAME := value inside the statement binds NAME as well
            consts.update(
                (n.target.id, node) for n in ast.walk(node) if isinstance(n, ast.NamedExpr)
            )
        elif not (
            isinstance(node, ast.Delete)
            or (isinstance(node, ast.If) and "__name__" in _names(node.test))
        ):
            # a for, with, try or if statement, NAME += value: not copied. Left aside: del NAME (the copy keeps
            # the name) and what stands under `if __name__ == ...` (runs in the module as a script only)
            other |= _binds(seg(node))
    for name in other:  # what the module binds there too would get another value in the copy
        defs.pop(name, None)
        consts.pop(name, None)
    missing = [n for n in names if n not in defs and n not in consts]
    if missing:
        raise SystemExit(f"not defined at top level of {module_path}: {missing} (see --api)")

    def statements(name):
        return [x for x in (defs.get(name), consts.get(name)) if x] + attrs.get(name, [])

    need, todo = [], list(names)
    while todo:
        n = todo.pop()
        if n not in need:
            need.append(n)
            todo += [m for x in statements(n) for m in _names(x) if m in defs or m in consts]
    nodes = sorted({id(x): x for n in need for x in statements(n)}.values(), key=lambda x: x.lineno)

    # a name that a statement outside the copy binds would be missing or have another value in the entrypoint
    for node in nodes:
        lost = sorted(_globals_read(seg(node)) & other)
        if lost:
            raise SystemExit(
                f"{module_path}: {getattr(node, 'name', f'the statement of line {node.lineno}')} needs "
                f"{', '.join(lost)}, which the module binds with a statement that this tool does not copy (a for, "
                "with, try or if statement, NAME += value). Nothing is written: import the module instead"
            )

    # a constant that needs a function or class when it runs stays among them, in the order of the module
    late = set(defs)
    for name, node in consts.items():
        if late & _names(node):
            late.add(name)

    def among_functions(node):
        return not isinstance(node, (ast.Assign, ast.AnnAssign)) or late & _names(node)

    out = [
        START,
        f"# Copied unchanged from MRFoundry {Path(module_path).name} (tested there): {', '.join(names)}",
    ]
    out += [seg(n) for n in imports] + [seg(n) for n in nodes if not among_functions(n)] + [""]
    for n in nodes:
        if among_functions(n):
            out += [seg(n), ""]
    out.append(END)
    return "\n".join(out) + "\n"


def _blocks(text):
    """[(start, end, file name of the module or None)] of the helper blocks in text."""
    out = []
    for m in BLOCK_RE.finditer(text):
        h = HEAD_RE.search(m.group(0))
        out.append((m.start(), m.end(), h.group(1) if h else None))
    return out


def _top_defs(text):
    """{name: code} of the top-level functions, classes and assignments of text."""
    out = {}
    for node in ast.parse(text).body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out[node.name] = ast.unparse(node)
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            for t in node.targets if isinstance(node, ast.Assign) else [node.target]:
                if isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name):
                    # NAME.attribute = value adds to the code of NAME
                    out[t.value.id] = out.get(t.value.id, "") + "\n" + ast.unparse(node)
                for name in _stored(t):
                    out[name] = ast.unparse(node)
    return out


def insert(block, target):
    """Put block (the text collect() returns) into the file target; return the path of the file.
    One block per module: the block of the same module (named in the second line of the block) is replaced, a block
    of another module is kept and the new one goes below the last block; without any block it goes after the last
    top-level import. The file is not written when it does not parse, or when it or another block defines a name of
    the new block with other code (SystemExit with the names)."""
    p = Path(target)
    text = p.read_text() if p.exists() else ""
    block = block.rstrip("\n")
    try:
        tree = ast.parse(text) if text.strip() else None
    except SyntaxError as e:
        raise SystemExit(
            f"{target} is not valid Python (line {e.lineno}: {e.msg}); fix it, then call this again"
        )
    head = HEAD_RE.search(block)
    module = head.group(1) if head else None
    blocks = _blocks(text)
    same = next((x for x in blocks if x[2] == module), None) or next(
        (x for x in blocks if x[2] is None), None
    )
    rest = text[: same[0]] + text[same[1] :] if same else text
    mine, theirs = _top_defs(block), _top_defs(rest)
    clash = sorted(n for n in mine if n in theirs and mine[n] != theirs[n])
    if clash:
        raise SystemExit(
            f"{target} already defines {', '.join(clash)} with other code (your own code or the block of another "
            f"module); the later definition would replace the first without notice. {target} is unchanged: "
            f"rename your own, or import one of the two modules instead of copying it"
        )
    if same:  # the block of the same module: replaced in place
        new = text[: same[0]] + block + text[same[1] :]
    elif blocks:  # blocks of other modules stay; the new one goes below them
        new = text[: blocks[-1][1]] + "\n\n" + block + text[blocks[-1][1] :]
    else:
        last = 0
        if tree is not None:
            for node in tree.body:
                docstring = isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant)
                if isinstance(node, (ast.Import, ast.ImportFrom)) or (docstring and last == 0):
                    last = node.end_lineno
                elif last:
                    break
        lines = text.splitlines()
        new = "\n".join(lines[:last] + ["", block, ""] + lines[last:]) + "\n"
    ast.parse(new)
    p.write_text(new)
    return str(p)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    into = None
    if "--into" in argv:
        i = argv.index("--into")
        into = argv[i + 1]
        del argv[i : i + 2]
    block = collect(argv[0], argv[1:])
    if into:
        path = insert(block, into)
        print(
            f"inserted {len(block.splitlines())} lines into {path} (blocks: "
            + ", ".join(x[2] or "unnamed" for x in _blocks(Path(path).read_text()))
            + ")"
        )
    else:
        sys.stdout.write(block)
    return 0


if __name__ == "__main__":
    sys.exit(main())
