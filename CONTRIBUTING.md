# Contributing to MRFoundry

Help make MRI research workflows easier to execute, check and reuse. We welcome
tested workflow improvements, new skills, scientific helper fixes, primary
references and corrections. The current skill collection is a starting point;
contributions can extend it to new methods and research areas.

## The five-minute contribution

You do not need to read the rest of this file to fix one link or add one paper:

1. Find the right file (table below) and edit it on GitHub — the pencil icon
   creates the branch and the PR for you.
2. Put the primary source in the PR description: the URL you opened, or the DOI.
3. Add a line under `## Unreleased` in `CHANGELOG.md`.

CI checks repository structure, shell scripts, links and upstream availability;
a maintainer reviews the content. Availability checks do not verify that a
source supports a scientific claim.

## From a research lesson to a shared skill

MRFoundry's [self-improvement workflow](docs/SELF-IMPROVEMENT.md) connects private
project experience to reviewed public guidance. For a workflow or helper change:

1. **Describe the trigger.** What task, output or assumption exposed the issue?
   Distinguish what you observed from your explanation of it.
2. **Propose a focused change.** Update the instruction or helper responsible
   for that decision. State the data, methods and conditions it applies to.
3. **Attach shareable evidence.** Provide a minimal example or source, the
   commands and environment, and the relevant output checks. Keep private
   `.mrfoundry/` notebooks, credentials and restricted data out of the PR.
4. **Check the effect.** For behavioral changes, show the relevant behavior
   before and after. Preserve a useful regression example and check another
   case when claiming broader reuse. Report regressions and exceptions.
5. **Submit for review.** Explain what a researcher should do differently.
   Maintainers review the scope, evidence and checks before merging.

Agents may help draft changes; contributors remain responsible for checking
them. A local observation can justify a narrowly scoped rule without being
presented as a general scientific conclusion. Citation or wording corrections
only need checks appropriate to that change.

## Where things live

| If your change is about… | Edit |
|---|---|
| Orientation, routing, project memory or cross-domain references | [`skills/mri-research/`](skills/mri-research/) |
| Running a study end-to-end, venues, manuscript mechanics | [`skills/mri-research-workflow/`](skills/mri-research-workflow/) |
| Pulse sequences, trajectories, RF, SMS, vendor SDKs | [`skills/pulse-sequence-design/`](skills/pulse-sequence-design/) |
| k-space to image: classical recon that *executes* (BART/SigPy, ESPIRiT, PICS, NUFFT) and anything **trained** (unrolled, self-supervised, generative priors) | [`skills/mri-reconstruction/`](skills/mri-reconstruction/) |
| Image or spectrum to a quantity: diffusion (DTI/DKI/NODDI, topup/eddy, CSD, tractography), perfusion, relaxometry, water-fat, QSM, spectroscopy | [`skills/quantitative-mri/`](skills/quantitative-mri/) |
| Magnets, gradients, coils, consoles, low-field, MR safety | [`skills/mri-hardware/`](skills/mri-hardware/) |

Deep background and citations belong in the owning skill's `references/*.md`; a
`SKILL.md` should stay short and actionable and link to them. Keep each topic in
**one** owner skill and cross-reference rather than duplicating — if you find a
topic with two owners or none, that's a bug worth an issue.

## Design philosophy (please preserve it)

MRFoundry combines **domain knowledge, executable helpers and research memory**.
Contributions should help an agent make a better decision or produce a result
that a researcher can inspect:

- **Link and summarize; do not vendor.** Never add datasets, model weights, or
  copyrighted text (textbook chapters, paywalled paper bodies). Cite the source
  and describe it in your own words.
- **Point to primary sources.** Prefer the original paper/repo over a
  secondary summary. Use awesome-lists as living indexes, not as the citation.
- **Keep the "which tool for which task" framing.** The reference files are
  organized to help a researcher *decide*, not just to enumerate.
- **Make checks explicit.** Say what artifact to inspect, what criterion to
  apply and what the check establishes. Preserve the distinction between a
  successful command and a scientifically useful result.

## Quality bar for additions

- **Verify every link and citation before submitting.** Confirm the URL
  resolves and the repo/paper exists (e.g., `gh repo view <owner>/<repo>`, or
  open the DOI). Broken or hallucinated links are the one thing that makes a
  reference hub worse than nothing.
- **Cite consistently.** Papers as `Author(s). "Title." Venue Year;Vol(Issue):
  Pages. doi:…` (or an `arXiv:XXXX.XXXXX` id). Repos as full GitHub URLs.
- **Match the file.** The reference set (each file in the `references/` folder of the
  skill that owns the subject) is: `foundations.md` (physics/courses/handbooks), `sequences-and-trajectories.md`
  (acquisition, RF, trajectories, SMS, correction), `hardware.md` (hardware +
  safety), `recon-methods.md` (reconstruction methods/papers + denoising +
  metrics), `tools.md` (reconstruction software), `data-and-formats.md`
  (formats + datasets), `analysis-processing.md` (structural/fMRI/dMRI, cardiac/
  body/MSK, segmentation, radiomics), `quantitative-and-spectroscopy.md`
  (qMRI + MRS), `literature-access.md` (paper/data APIs & MCP), `publishing.md`
  (journals, LaTeX, reporting standards), `radiology-primer.md` (contrast
  reading, non-diagnostic). Put each addition in the matching file; if a topic
  spans files, add a short cross-reference rather than duplicating.
- **Stay concise.** Each entry should earn its place — one to three lines of
  what it is and when to reach for it.

## Rules for helpers, checks and their text

These rules come from an audit of every unit after 0.14.0. Each one names something that went wrong.

- **A helper has a test that can fail, and CI runs it.** `skills/*/scripts/test_*.py` run in the `helper-tests` job. The truth in a
  test comes from a closed form or from a forward model that shares no code with the helper. A test written from the helper's
  own formula passed while the documented validation of the same helper failed.
- **A fix comes with a test that fails on the old code.** Say in the pull request which line failed before.
- **Existing calls keep their result.** New behaviour goes behind a new keyword, appended after the existing ones, with a
  default that returns the old value. If the old value is a bug, change it and list the call with old and new value in the
  changelog under "Changed results".
- **The docstring is the contract.** `python <module>.py --api <function>` prints it, so it states every argument with unit
  and axis order, the return value and the convention (sign, time origin, which noise). Every helper module carries the
  same `--api` block; do not adapt it.
- **Text is true to the code and short.** A `SKILL.md` has at most 8,000 characters, a card (`references/card-<name>.md`) at
  most 4,000; a call form in text uses the real parameter names; a rule that a helper enforces is deleted from the text.
  `.github/scripts/validate_repo.py` checks these.
- **A check says what it did not check.** No `PASS` without a measurement, no clean last line when nothing looked at the
  result. One vocabulary: `PASS`, `FAIL`, `WARN`, `NOT CHECKED`, with the verdict in the exit status.
- **One statement per line, and CI checks the style.** `ruff format --check .` and `ruff check .` run in the `style` job
  with the configuration in `ruff.toml`; run `ruff format .` before you commit. The helpers had 1,731 lines with several
  statements each, and the first lint run found 1,056 items, among them values that were computed and never read.
- **A private top-level name has one meaning in the package.** `inline_helpers.py` copies helpers of several modules into
  one entrypoint, and it cannot copy from two modules that give `_name` different code. The validator lists such names.
  Four existed, and the tool refused the helpers of those modules.

## Keep the package independent of its evaluation

MRFoundry is evaluated on [MRI Agent Bench](https://github.com/KeWang0622/MRIAgentBench), and the public task families of
that benchmark were also seen while the skills were written. A change must therefore be something a careful MRI researcher
would do in any study of that kind, and must not be shaped by one task:

1. No check that repeats the computation of a task's scoring. Where no general source gives a limit, print the number and
   give no verdict.
2. A new threshold or tolerance has no default unless its docstring derives it from physics or statistics.
3. Test fixtures use neutral values chosen for the test, not the values of a benchmark task.
4. A sign, polarity, neighbourhood or border convention is an explicit argument; the package holds no list of "alternative
   readings" of a definition.
5. No file name, key name, folder layout or wording taken from a task statement; no sentence about scoring, graders, hidden
   or public test data.
6. A method may equal a published reference recipe only with its citation and a test on a case unlike any task.
7. Names of functions, flags and files carry MRI vocabulary, not task vocabulary.
8. The release notes say which lessons were informed by observed failures of evaluated task families.

A reviewer checks the diff against these rules before a release; the changelog records the base and head commit of
that review.

## How to propose a change

1. Fork and create a branch (`main` is protected; everything lands via PR).
2. Edit the relevant skill, reference or helper. For a new skill, add its
   `SKILL.md`, register it in `skills.sh.json`, and link it from the README.
3. Add a bullet to `CHANGELOG.md` under the `## Unreleased` heading.
4. Open a pull request with the problem, change, evidence and validation.

Run the repository checks from the root (stdlib-only Python):

```bash
python3 .github/scripts/validate_repo.py      # structure, versions, links-on-disk
python3 .github/scripts/check_upstreams.py    # upstream availability; requires network
```

For changes to project-memory initialization, also run
`python3 -m unittest discover -s .github/tests`. For scientific helpers or
workflow instructions, run the relevant task checks and report the commands
and results in the PR; CI does not run every MRI helper test.

## Maintainer release checklist

CI enforces a consistent version across `skills/*/SKILL.md` frontmatter and
`CITATION.cff`; any version fields in the README must also agree. To cut a release:

1. Update all skill versions and `CITATION.cff`, including its `date-released`.
   Update any versioned README fields if present.
2. Write the `CHANGELOG.md` section and move anything from `## Unreleased` into
   it.
3. Merge via PR, tag `vX.Y.Z`, and publish the GitHub release.
4. Repoint that version's CHANGELOG link definition at the new release tag (it
   points at a `compare/` range until the tag exists, so link-checking passes on
   the PR).

## Scope reminders

- The **radiology primer** is deliberately non-diagnostic background. Do not
  turn it into clinical guidance.
- Respect **dataset access terms** (e.g., the fastMRI data-use agreement). Do
  not add instructions that circumvent an access gate.

Questions or larger proposals (e.g., a new reference area) are welcome as an
issue first, so we can align on scope before you invest the work.
