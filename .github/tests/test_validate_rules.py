"""The validator's rules on reading budgets, the shared --api block, names in text, wording and private names
must be able to fail.

Each case builds a small valid package in a temporary folder, plants one violation and expects the validator to
exit 1 with a message that names it. The unplanted package must pass, so a rule that fires on everything fails here.
A tree that lacks a file the validator reads gets an error line, not a traceback; the lines and their order depend
neither on the order in which the file system lists names nor on the hash seed.
"""

import ast
import importlib.util
import os
import subprocess
import sys
import tempfile
import textwrap
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
VALIDATOR = os.path.join(ROOT, ".github", "scripts", "validate_repo.py")
spec = importlib.util.spec_from_file_location("validate_repo", VALIDATOR)
validator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(validator)


def shared_api_block():
    """The --api block as the package ships it (taken from the first helper module that carries one)."""
    for path in validator.helper_modules(os.path.join(ROOT, "skills")):
        text = validator.read(path)
        block = validator.api_block(ast.parse(text), text)
        if block is not None:
            return block + "\n"
    raise AssertionError("no helper module carries an --api block")


SKILL = textwrap.dedent("""\
    ---
    name: demo-skill
    description: >-
      Read before fitting a decay curve.
    metadata:
      author: Test
      version: "1.0.0"
    ---

    # Demo

    | Quantity | Use (`scripts/`) | Card (read before calling) |
    |---|---|---|
    | Decay | `demo_lib.py`: `fit_decay`, `DECAY_UNITS` | [decay](references/card-decay.md) |

    Call `fit_decay(signal, te_s)`; worked example in `scripts/test_demo_lib.py`.
    """)
LIB = (
    '"""Demo helpers. Times in seconds."""\n{api}DECAY_UNITS = "s"\n\n\ndef fit_decay(signal, te_s, noise_sigma=None):\n'
    '    """Return T2 in seconds from `signal` sampled at echo times `te_s` (s)."""\n    return 1.0\n'
)


def make_package(folder, api):
    os.makedirs(os.path.join(folder, "skills", "demo-skill", "scripts"))
    os.makedirs(os.path.join(folder, "skills", "demo-skill", "references"))

    def w(rel, text):
        with open(os.path.join(folder, rel), "w", encoding="utf-8") as fh:
            fh.write(text)

    w("skills.sh.json", '{"groupings": [{"skills": ["demo-skill"]}]}')
    w("CITATION.cff", "version: 1.0.0\n")
    w("README.md", "[demo](skills/demo-skill/SKILL.md)\n")
    w("skills/demo-skill/SKILL.md", SKILL)
    w(
        "skills/demo-skill/references/card-decay.md",
        "Echo times in seconds: `fit_decay(signal, te_s)`.\n",
    )
    w("skills/demo-skill/scripts/demo_lib.py", LIB.format(api=api))
    w("skills/demo-skill/scripts/other_lib.py", LIB.format(api=api))
    w("skills/demo-skill/scripts/test_demo_lib.py", "print('PASS')\n")


# runs the validator while os.walk and os.listdir list the names of every folder forwards or backwards
LISTING = textwrap.dedent("""\
    import os, runpy, sys

    walk, listdir, backwards = os.walk, os.listdir, sys.argv.pop() == "backwards"

    def ordered_walk(top):
        for root, dirs, files in walk(top):
            dirs.sort(reverse=backwards)
            files.sort(reverse=backwards)
            yield root, dirs, files

    os.walk = ordered_walk
    os.listdir = lambda path: sorted(listdir(path), reverse=backwards)
    runpy.run_path(sys.argv[1], run_name="__main__")
    """)


def run(folder, listing=None, **environ):
    """(exit status, output) of the validator in folder; listing: "forwards" or "backwards", the order in which
    the folders list their names; environ: variables for this run."""
    command = [VALIDATOR] if listing is None else ["-c", LISTING, VALIDATOR, listing]
    r = subprocess.run(
        [sys.executable, "-B", *command],
        cwd=folder,
        capture_output=True,
        text=True,
        env=dict(os.environ, **environ),
    )
    return r.returncode, r.stdout + r.stderr


class ValidatorRules(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name
        make_package(self.dir, shared_api_block())

    def tearDown(self):
        self.tmp.cleanup()

    def edit(self, rel, old, new):
        p = os.path.join(self.dir, rel)
        with open(p, encoding="utf-8") as fh:
            text = fh.read()
        self.assertIn(old, text)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(text.replace(old, new))

    def expect_fail(self, fragment):
        code, out = run(self.dir)
        self.assertEqual(code, 1, out)
        self.assertIn(fragment, out)

    def expect_lines(self, *lines, **environ):
        """The validator exits 1 and prints these error lines and no other."""
        printed = "".join(f"::error::{line}\n" for line in lines)
        self.assertEqual(run(self.dir, **environ), (1, printed))

    def test_clean_package_passes(self):
        code, out = run(self.dir)
        self.assertEqual(code, 0, out)

    def test_tree_without_readme(self):
        os.remove(os.path.join(self.dir, "README.md"))
        self.expect_lines("README.md: missing")

    def test_tree_without_citation_file(self):
        os.remove(os.path.join(self.dir, "CITATION.cff"))
        self.expect_lines("CITATION.cff: missing")

    def test_skill_folder_with_references_and_no_skill_md(self):
        os.remove(os.path.join(self.dir, "skills", "demo-skill", "SKILL.md"))
        self.expect_lines("skills/demo-skill/SKILL.md: missing SKILL.md")

    def test_registry_of_another_form(self):
        form = '{"groupings": [{"skills": ["demo-skill"]}]}'
        for other in (
            '["demo-skill"]',
            '{"groupings": [{"skills": [1, "demo-skill"]}]}',
            '{"groupings": [{"skills": "demo-skill"}]}',
        ):
            with self.subTest(other):
                self.edit("skills.sh.json", form, other)
                self.expect_lines(
                    'skills.sh.json: not of the form {"groupings": [{"skills": ["<skill>", ...]}, ...]}'
                )
                form = other

    def test_lines_do_not_depend_on_the_listing_order(self):
        for rel in ("references/card-decay.md", "references/more.md", "scripts/notes.md"):
            with open(os.path.join(self.dir, "skills", "demo-skill", rel), "a") as fh:
                fh.write("[gone](gone.md), `scripts/test_gone.py`, the grader\n")
        forwards = run(self.dir, "forwards")
        self.assertEqual(forwards, run(self.dir, "backwards"))
        for rule in ("does not resolve", "which no skill ships", "speaks about a test set"):
            self.assertEqual(forwards[1].count(rule), 3, forwards[1])

    def test_skill_over_the_reading_budget(self):
        self.edit(
            "skills/demo-skill/SKILL.md",
            "# Demo",
            "# Demo\n\n" + "A sentence of filler text. " * 320,
        )
        self.expect_fail("reading budget")

    def test_card_over_its_budget(self):
        self.edit(
            "skills/demo-skill/references/card-decay.md",
            "Echo times",
            "Echo times " + "and more words " * 300,
        )
        self.expect_fail("card budget")

    def test_api_block_that_drifted(self):
        self.edit(
            "skills/demo-skill/scripts/other_lib.py", "_sys.exit(0)", "print('extra'); _sys.exit(0)"
        )
        # one block against one: the block of the first module is the reference, with every hash seed
        for seed in "01234567":
            self.expect_lines(
                "skills/demo-skill/scripts/other_lib.py: its --api block differs from the one most helper "
                "modules carry (paste the shared block unchanged)",
                PYTHONHASHSEED=seed,
            )

    def test_route_names_a_function_the_module_lacks(self):
        self.edit(
            "skills/demo-skill/SKILL.md",
            "`fit_decay`, `DECAY_UNITS`",
            "`fit_decay`, `fit_recovery`",
        )
        self.expect_fail("`fit_recovery`")

    def test_call_form_with_a_wrong_parameter_name(self):
        self.edit(
            "skills/demo-skill/SKILL.md", "`fit_decay(signal, te_s)`", "`fit_decay(signal, te)`"
        )
        self.expect_fail("not a parameter of `fit_decay`")

    def test_named_script_that_is_not_shipped(self):
        self.edit(
            "skills/demo-skill/SKILL.md", "`scripts/test_demo_lib.py`", "`scripts/test_decay.py`"
        )
        self.expect_fail("which no skill ships")

    def test_import_that_the_text_never_names(self):
        self.edit(
            "skills/demo-skill/scripts/demo_lib.py",
            "    return 1.0",
            "    import sigpy\n    return 1.0",
        )
        self.expect_fail("imports `sigpy`")

    def test_wording_about_a_test_set(self):
        self.edit(
            "skills/demo-skill/references/card-decay.md",
            "Echo times",
            "The grader integrates the amplitudes. Echo times",
        )
        self.expect_fail("speaks about a test set")

    def test_url_to_a_file_of_the_package(self):
        self.edit(
            "skills/demo-skill/references/card-decay.md",
            "Echo times",
            "See https://github.com/KeWang0622/MRFoundry/blob/main/skills/x.md. Echo times",
        )
        self.expect_fail("use a relative path")

    def test_private_name_with_other_code_in_two_modules(self):
        end = "    return 1.0\n"
        shared = "\n\n_GAIN = 2.0\n\n\ndef _scale(x):\n"
        self.edit(
            "skills/demo-skill/scripts/demo_lib.py", end, end + shared + "    return _GAIN * x\n"
        )
        self.edit(
            "skills/demo-skill/scripts/other_lib.py", end, end + shared + "    return x / _GAIN\n"
        )
        code, out = run(self.dir)
        self.assertEqual(code, 1, out)
        self.assertRegex(
            out,
            r"other_lib\.py: defines the private name `_scale` with other code than \S*demo_lib\.py ",
        )
        self.assertNotIn("`_GAIN`", out)

    def test_private_names_of_a_tuple_assignment_with_other_code(self):
        end = "    return 1.0\n"
        self.edit(
            "skills/demo-skill/scripts/demo_lib.py", end, end + "\n\n_LOW, _HIGH = 0.0, 1.0\n"
        )
        self.edit(
            "skills/demo-skill/scripts/other_lib.py", end, end + "\n\n_LOW, _HIGH = 0.0, 2.0\n"
        )
        code, out = run(self.dir)
        self.assertEqual(code, 1, out)
        for name in ("`_LOW`", "`_HIGH`"):
            self.assertIn(f"defines the private name {name} with other code", out)

    def test_private_name_with_the_same_code_in_two_modules(self):
        end = "    return 1.0\n"
        self.edit(
            "skills/demo-skill/scripts/demo_lib.py",
            end,
            end + "\n\ndef _scale(x):\n    return 2.0 * x\n",
        )
        self.edit(
            "skills/demo-skill/scripts/other_lib.py",
            end,
            end + "\n\ndef _scale(x):  # the same code in another layout\n\n    return 2.0 * x\n",
        )
        code, out = run(self.dir)
        self.assertEqual(code, 0, out)


if __name__ == "__main__":
    unittest.main()
