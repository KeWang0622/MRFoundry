#!/usr/bin/env python3
"""Repo structure validation for CI (standard library only).

Every check here exists because something actually broke once.

  1. skills.sh.json is valid JSON.
  2. Every skills/<name>/SKILL.md has frontmatter with name, description,
     metadata.version, and metadata.author.
  3. The frontmatter `name` matches its directory name (they are two different
     identifiers and drifted apart before).
  4. `description` is at most 1024 characters -- the hard limit skill validators
     enforce. A too-long description fails silently at install time.
  5. One source of truth for the version: all SKILL.md files, CITATION.cff,
     and any optional README version fields must agree. v0.6.0 claimed to have "aligned all version
     numbers" while five skills sat at 0.1.0.
  6. The skills listed in skills.sh.json exactly match the skills/<name>/ folders.
  7. Every relative Markdown link inside skills/ resolves on disk, and every
     references/*.md file is named in the SKILL.md of its own skill (an orphaned
     reference file is a file no agent will ever open).
  8. The README expert table lists every shipped skill.
  9. Reading budgets: a SKILL.md has at most 8,000 characters and a card
     (references/card-*.md) at most 4,000. A harness that returns 10,000
     characters per read dropped the middle of an 11,794-character SKILL.md,
     and with it four checks, without any test noticing.
 10. Every helper module carries the same `--api` block (one copy had drifted
     in eleven modules), and `--api` output stays under 10,000 characters.
 11. Text names only what the code has: a route cell of the form
     `module.py`: `name`, ... lists public names of that module; a script file
     named in backticks exists; a third-party import of a helper is named in
     the SKILL.md of its skill ("numpy and scipy cover every helper" was
     written next to a helper that imports sigpy).
 12. Package text speaks to any MRI user: no sentence about graders, hidden
     or public test data or evaluation runs, and no link to this repository's
     own files by URL (the installed copy is the version in use).
 13. A private top-level name (function, class or constant) that two helper
     modules define has the same code in both. inline_helpers.py refuses to
     copy from two modules that define one name differently; four such names
     existed, and the tool exited 1 on helpers of those modules.
"""

import ast
import functools
import json
import os
import re
import subprocess
import sys

DESCRIPTION_LIMIT = 1024
SKILL_LIMIT, CARD_LIMIT, API_LIMIT = 8000, 4000, 10000
LINK_RE = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")
# the test of the `if` statement that opens the --api block, as ast.unparse writes it
API_TEST = "__name__ == '__main__' and '--api' in"
ROUTE_RE = re.compile(r"`(?:[\w./-]*/)?([A-Za-z0-9_]+\.py)`:((?:\s*`[^`|]+`\s*,?)+)")
TOKEN_RE = re.compile(r"`([^`]+)`")
FILE_RE = re.compile(
    r"`(?:[\w.-]+/)*((?:test_|mrfoundry_)[A-Za-z0-9_]+\.(?:py|sh|jl))`|`(?:[\w.-]+/)*scripts/([A-Za-z0-9_]+\.(?:py|sh|jl))`"
)
CALL_RE = re.compile(r"`([A-Za-z_][A-Za-z0-9_]*)\(([^`()]*(?:\([^`()]*\)[^`()]*)*)\)`")
WORDING = re.compile(
    r"\bgraders?\b|\bgraded\b|hidden (?:object|case|rerun|test)|public (?:one|inputs)\b|evaluation runs?\b",
    re.I,
)
OWN_URL = re.compile(r"github\.com/KeWang0622/MRFoundry/(?:blob|tree|raw)/", re.I)
errors = []


def fail(msg):
    errors.append(msg)


@functools.cache
def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


@functools.cache
def read_root(name):
    """The text of a file of the repository root; None, and one error line, when the file is missing."""
    if not os.path.isfile(name):
        fail(f"{name}: missing")
        return None
    return read(name)


def walk(top):
    """os.walk(top) as (folder, file names), folders and names in sorted order: the lines of a rule come out in
    the same order on every file system."""
    for root, dirs, files in os.walk(top):
        dirs.sort()
        yield root, sorted(files)


def parse_frontmatter(text, path):
    """Minimal YAML-subset frontmatter parser (stdlib only).

    Handles exactly what these files use: top-level scalars, `>-` folded block
    scalars, and one level of nesting under `metadata:`. Folded scalars are
    joined with single spaces, which matches YAML for blocks without blank lines.
    """
    if not text.startswith("---"):
        fail(f"{path}: missing YAML frontmatter")
        return None
    parts = text.split("---", 2)
    if len(parts) < 3:
        fail(f"{path}: unterminated YAML frontmatter")
        return None
    lines = parts[1].splitlines()
    data, i = {}, 0
    while i < len(lines):
        line = lines[i]
        i += 1
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        m = re.match(r"^(\S[^:]*):\s*(.*)$", line)
        if not m:
            continue
        key, value = m.group(1), m.group(2).strip()
        if value in (">-", ">", "|", "|-"):  # folded / literal block
            block = []
            while i < len(lines) and (not lines[i].strip() or lines[i].startswith(" ")):
                block.append(lines[i].strip())
                i += 1
            data[key] = " ".join(b for b in block if b)
        elif value == "":  # nested mapping, e.g. metadata:
            nested = {}
            while i < len(lines) and lines[i].startswith(" "):
                nm = re.match(r"^\s+(\S[^:]*):\s*(.*)$", lines[i])
                i += 1
                if nm:
                    nested[nm.group(1)] = nm.group(2).strip().strip('"').strip("'")
            data[key] = nested
        else:
            data[key] = value.strip('"').strip("'")
    return data


def helper_modules(skills="skills"):
    """Paths of the helper modules: every <skills>/<name>/scripts/*.py that is not a test, in sorted order."""
    for skill in sorted(os.listdir(skills)):
        scripts = os.path.join(skills, skill, "scripts")
        for fn in sorted(os.listdir(scripts)) if os.path.isdir(scripts) else []:
            if fn.endswith(".py") and not fn.startswith("test_"):
                yield os.path.join(scripts, fn)


def api_block(tree, text):
    """The lines of the --api block: from its `if` line to the `_sys.exit(0)` that ends it."""
    for node in tree.body:
        if isinstance(node, ast.If) and ast.unparse(node.test).startswith(API_TEST):
            # node.lineno counts the lines that "\n" ends; splitlines() also breaks at a form feed
            lines = "\n".join(text.split("\n")[node.lineno - 1 :]).splitlines()
            for end in range(1, len(lines)):
                if lines[end].strip() == "_sys.exit(0)":
                    return "\n".join(lines[: end + 1])
            return lines[0]
    return None


def split_args(s):
    out, depth, cur = [], 0, ""
    for ch in s:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    return [a for a in out + [cur.strip()] if a]


def private_definitions(tree):
    """{name: code} of the private top-level functions, classes and constants of a module (not __dunder__ names);
    the code is the dump of the syntax tree, so layout and comments do not count."""
    found = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names = [node.name]
        elif isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            names = [  # NAME = value and every name of a tuple target
                n.id
                for t in targets
                for n in ast.walk(t)
                if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)
            ]
        else:
            continue
        for name in names:
            if name.startswith("_") and not (name.startswith("__") and name.endswith("__")):
                found[name] = ast.dump(node)
    return found


def check_frontmatter(skill_dirs):
    """Rules 2 to 5. Returns the versions the SKILL.md files state, sorted, each once."""
    versions = {}
    for d in skill_dirs:
        p = os.path.join("skills", d, "SKILL.md")
        if not os.path.isfile(p):
            fail(f"{p}: missing SKILL.md")
            continue
        fm = parse_frontmatter(read(p), p)
        if fm is None:
            continue

        name = fm.get("name")
        desc = fm.get("description")
        meta = fm.get("metadata") or {}

        if not name:
            fail(f"{p}: frontmatter missing 'name'")
        elif name != d:
            fail(f"{p}: frontmatter name '{name}' does not match directory '{d}'")

        if not desc:
            fail(f"{p}: frontmatter missing 'description'")
        elif len(desc) > DESCRIPTION_LIMIT:
            fail(
                f"{p}: description is {len(desc)} chars, over the "
                f"{DESCRIPTION_LIMIT}-char limit (trim by {len(desc) - DESCRIPTION_LIMIT})"
            )

        if not meta.get("author"):
            fail(f"{p}: frontmatter missing 'metadata.author'")
        if not meta.get("version"):
            fail(f"{p}: frontmatter missing 'metadata.version'")
        else:
            versions[p] = meta["version"]

    distinct = sorted(set(versions.values()))
    if len(distinct) > 1:
        fail(
            "skill versions disagree: " + ", ".join(f"{p}={v}" for p, v in sorted(versions.items()))
        )
    elif distinct:
        version = distinct[0]

        citation = read_root("CITATION.cff")
        if citation is not None:
            m = re.search(r"^version:\s*(\S+)\s*$", citation, re.M)
            if not m:
                fail("CITATION.cff: no 'version:' field found")
            elif m.group(1).strip('"').strip("'") != version:
                fail(f"CITATION.cff version {m.group(1)} != skill version {version}")

        readme = read_root("README.md") or ""
        badge = re.search(r"badge/version-([0-9][^-\s)]*)-", readme)
        if badge and badge.group(1) != version:
            fail(f"README.md badge version {badge.group(1)} != skill version {version}")
        bibtex = re.search(r"version\s*=\s*\{([^}]+)\}", readme)
        if bibtex and bibtex.group(1) != version:
            fail(f"README.md BibTeX version {bibtex.group(1)} != skill version {version}")
    return distinct


def check_registry(reg, skill_dirs):
    """Rule 6: skills.sh.json and the folders list the same skills."""
    try:
        groups = [g.get("skills", []) for g in reg.get("groupings", [])]
        well_formed = all(
            isinstance(g, list) and all(isinstance(s, str) for s in g) for g in groups
        )
    except (AttributeError, TypeError):
        well_formed = False
    if not well_formed:
        fail('skills.sh.json: not of the form {"groupings": [{"skills": ["<skill>", ...]}, ...]}')
        return
    listed = {s for g in groups for s in g}
    folders = set(skill_dirs)
    for miss in sorted(folders - listed):
        fail(f"skills.sh.json: folder '{miss}' is not listed in any grouping")
    for miss in sorted(listed - folders):
        fail(f"skills.sh.json: lists '{miss}' but skills/{miss}/ does not exist")


def check_links(skill_dirs):
    """Rule 7: relative links resolve on disk; a skill routes to every reference file it holds and to no other."""
    for root, files in walk("skills"):
        for fn in files:
            if not fn.endswith(".md"):
                continue
            p = os.path.join(root, fn)
            for target in LINK_RE.findall(read(p)):
                if re.match(r"^(https?:|mailto:|#)", target):
                    continue
                resolved = os.path.normpath(os.path.join(root, target.split("#")[0]))
                if not os.path.exists(resolved):
                    fail(f"{p}: relative link '{target}' does not resolve ({resolved})")

    for d in skill_dirs:
        skill_md = os.path.join("skills", d, "SKILL.md")
        ref_dir = os.path.join("skills", d, "references")
        if not (os.path.isdir(ref_dir) and os.path.isfile(skill_md)):
            continue  # rule 2 reports a skill without SKILL.md
        routed = set(re.findall(r"(?<![\w/.-])references/([A-Za-z0-9._-]+\.md)", read(skill_md)))
        on_disk = {f for f in os.listdir(ref_dir) if f.endswith(".md")}
        for orphan in sorted(on_disk - routed):
            fail(f"{skill_md}: references/{orphan} exists but the skill does not route to it")
        for dangling in sorted(routed - on_disk):
            fail(f"{skill_md}: routes to references/{dangling}, which does not exist")


def check_readme_table(skill_dirs):
    """Rule 8: the README links every skill."""
    readme = read_root("README.md")
    for d in skill_dirs:
        if readme is not None and f"skills/{d}/SKILL.md" not in readme:
            fail(f"README.md: skill '{d}' is not linked in the expert table")


def check_reading_budgets(skill_dirs):
    """Rule 9: the length of every SKILL.md and of every card."""
    for d in skill_dirs:
        p = os.path.join("skills", d, "SKILL.md")
        if os.path.isfile(p):
            n = len(read(p))
            if n > SKILL_LIMIT:
                fail(
                    f"{p}: {n} characters, over the {SKILL_LIMIT}-character reading budget (move one quantity's text to a card)"
                )
        ref_dir = os.path.join("skills", d, "references")
        for fn in sorted(os.listdir(ref_dir)) if os.path.isdir(ref_dir) else []:
            if fn.startswith("card-") and fn.endswith(".md"):
                n = len(read(os.path.join(ref_dir, fn)))
                if n > CARD_LIMIT:
                    fail(
                        f"{os.path.join(ref_dir, fn)}: {n} characters, over the {CARD_LIMIT}-character card budget"
                    )


def check_api_blocks():
    """Rule 10. Returns {path: syntax tree} of the helper modules that parse."""
    blocks, trees = {}, {}
    for path in helper_modules():
        text = read(path)
        try:
            trees[path] = ast.parse(text)
        except SyntaxError as e:
            fail(f"{path}: does not parse: {e}")
            continue
        block = api_block(trees[path], text)
        if block is not None:
            blocks[path] = block
    if blocks:
        # on a tie the block of the first module in sorted order
        values = list(blocks.values())
        reference = max(values, key=values.count)
        for path, block in sorted(blocks.items()):
            if block != reference:
                fail(
                    f"{path}: its --api block differs from the one most helper modules carry (paste the shared block unchanged)"
                )
            try:
                out = subprocess.run(
                    [sys.executable, "-B", path, "--api"],
                    capture_output=True,
                    text=True,
                    timeout=60,
                    env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
                )
                if out.returncode != 0:
                    fail(f"{path}: `--api` exits {out.returncode}")
                elif len(out.stdout) > API_LIMIT:
                    fail(
                        f"{path}: `--api` prints {len(out.stdout)} characters, over {API_LIMIT} (shorten first docstring sentences)"
                    )
            except Exception as e:  # noqa: BLE001
                fail(f"{path}: `--api` could not run: {e}")
    return trees


def check_names_in_text(skill_dirs, trees):
    """Rule 11: route cells, script names and call forms of the text against the helper modules; their imports
    against the text."""
    module_names, func_params, func_kwargs = {}, {}, set()
    for path, tree in trees.items():
        names = module_names.setdefault(os.path.basename(path), set())
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and not node.name.startswith("_"):
                names.add(node.name)
                if isinstance(node, ast.FunctionDef):
                    args = node.args
                    params = {a.arg for a in args.posonlyargs + args.args + args.kwonlyargs}
                    names.update(params)
                    func_params.setdefault(node.name, set()).update(params)
                    if args.kwarg or args.vararg:
                        func_kwargs.add(node.name)
            elif isinstance(node, ast.Assign):
                names.update(
                    t.id
                    for t in node.targets
                    if isinstance(t, ast.Name) and not t.id.startswith("_")
                )
    script_files = set()
    for d in skill_dirs:
        sdir = os.path.join("skills", d, "scripts")
        if os.path.isdir(sdir):
            script_files.update(os.listdir(sdir))
    local = {os.path.splitext(f)[0] for f in script_files}
    stdlib = set(getattr(sys, "stdlib_module_names", ()))

    for d in skill_dirs:
        sroot = os.path.join("skills", d)
        skill_text_all = ""
        for root, files in walk(sroot):
            for fn in files:
                if not fn.endswith(".md"):
                    continue
                p = os.path.join(root, fn)
                text = read(p)
                skill_text_all += text
                for mod, cell in ROUTE_RE.findall(text):
                    if mod not in module_names:
                        continue
                    for tok in TOKEN_RE.findall(cell):
                        name = re.split(r"[(\s=]", tok.strip(), maxsplit=1)[0]
                        if name.startswith("-") or not re.fullmatch(
                            r"[A-Za-z_][A-Za-z0-9_]*", name
                        ):
                            continue
                        if name not in module_names[mod]:
                            fail(
                                f"{p}: names `{name}` as part of `{mod}`, which has no public function, argument or constant of that name"
                            )
                for pair in FILE_RE.findall(text):
                    script = pair[0] or pair[1]
                    if script not in script_files:
                        fail(f"{p}: names the script `{script}`, which no skill ships")
                for func, call_args in CALL_RE.findall(text):
                    if func not in func_params or func in func_kwargs:
                        continue
                    for arg in split_args(call_args):
                        key = arg.split("=", 1)[0].strip() if "=" in arg else arg
                        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", key):
                            continue  # a value, an expression or an ellipsis
                        if key not in func_params[func]:
                            fail(
                                f"{p}: call form `{func}(...)` uses `{key}`, which is not a parameter of `{func}` "
                                f"(parameters: {', '.join(sorted(func_params[func]))})"
                            )
        # third-party imports of this skill's helpers are named in its text
        for path, tree in trees.items():
            if not path.startswith(sroot + os.sep):
                continue
            for node in ast.walk(tree):
                mods = []
                if isinstance(node, ast.Import):
                    mods = [a.name.split(".")[0] for a in node.names]
                elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
                    mods = [node.module.split(".")[0]]
                for m in mods:
                    if m in stdlib or m in local or m in ("numpy", "scipy") or m.startswith("_"):
                        continue
                    if not re.search(re.escape(m), skill_text_all, re.I):
                        fail(
                            f"{path}: imports `{m}`, which the text of skills/{d} never names (say where it is needed)"
                        )


def check_wording():
    """Rule 12: no sentence about a test set, no URL to a file of this package."""
    for root, files in walk("skills"):
        for fn in files:
            if not fn.endswith((".md", ".py", ".sh", ".jl")):
                continue
            p = os.path.join(root, fn)
            for k, line in enumerate(read(p).splitlines(), 1):
                m = WORDING.search(line)
                if m:
                    fail(
                        f"{p}:{k}: '{m.group(0)}' speaks about a test set; say what any reader of the file or the data does"
                    )
                if OWN_URL.search(line):
                    fail(f"{p}:{k}: links a file of this package by URL; use a relative path")


def check_private_names(trees):
    """Rule 13: a private name is compared with the first helper module, in sorted order, that defines it."""
    first = {}
    for path, tree in trees.items():
        for name, code in private_definitions(tree).items():
            other, other_code = first.setdefault(name, (path, code))
            if code != other_code:
                fail(
                    f"{path}: defines the private name `{name}` with other code than {other} (inline_helpers.py "
                    "refuses to copy from two modules that define one name differently: rename one, or give both "
                    "the same code)"
                )


def main():
    try:
        reg = json.loads(read("skills.sh.json"))
    except Exception as e:  # noqa: BLE001
        print(f"::error file=skills.sh.json::invalid JSON: {e}")
        return 1
    skill_dirs = sorted(d for d in os.listdir("skills") if os.path.isdir(os.path.join("skills", d)))
    versions = check_frontmatter(skill_dirs)
    check_registry(reg, skill_dirs)
    check_links(skill_dirs)
    check_readme_table(skill_dirs)
    check_reading_budgets(skill_dirs)
    trees = check_api_blocks()
    check_names_in_text(skill_dirs, trees)
    check_wording()
    check_private_names(trees)
    if errors:
        for e in errors:
            print(f"::error::{e}")
        return 1
    print(
        f"OK: {len(skill_dirs)} skills at version {versions[0] if versions else '?'}; "
        "skills.sh.json valid; frontmatter complete and within the description limit; "
        "versions aligned; registry matches folders; relative links and routing table resolve; "
        "reading budgets, the shared --api block, names in text, wording and private names hold."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
