---
name: mri-research-workflow
description: >-
  Read before designing, analysing, writing up or reviewing an MRI study:
  results sections with a claim ledger, referee reports, gaps and proposals
  from a supplied corpus, sample size and repeatability (ICC with CI) from
  pilot data, group comparisons, cutoffs and held-out splits. Use it, not the
  method skills, for manuscripts. Prevents overclaiming, numbers that do not
  match the data, non-verbatim quotes, wrong statistical units and over-limit
  texts. Ships a writing checker, study statistics and the finish check every
  MRFoundry skill runs.
metadata:
  author: Ke Wang
  version: "0.14.0"
---

# MRFoundry: MRI Research Workflow (studies, statistics, write-ups, reviews, deliverables)

## Route

| Task | Read | Check before finishing |
|---|---|---|
| Results section, abstract, claim ledger | [write-results](references/write-results.md) | `scripts/write_check.py --claims ...` |
| Methods/statistics review of a manuscript | [write-review](references/write-review.md) | `scripts/write_check.py --quotes ...` |
| Research gap and proposal from a supplied corpus | [write-proposal](references/write-proposal.md) | `scripts/write_check.py --ids ... --schema ...` |
| Repeatability and sample size from pilot data | [plan-sample-size](references/plan-sample-size.md) | `scripts/write_check.py --schema ... --numbers-in ...` |
| Group statistics, repeatability, cutoffs | `scripts/study_stats.py` (table below) | finish check with `--json FILE:KEY=LOW..HIGH` |
| Study or method-comparison design: baselines, endpoints, ablations, failure tests | [evaluation guide](references/evaluation-and-attribution.md) | |
| Paper planning, venues, reviewer responses | [paper-writing guide](references/paper-writing.md), [venue guide](references/publishing.md) | |
| Literature summary or related work | [literature access](references/literature-access.md): state topic and date window, verify primary records, merge versions, label abstract-only items, keep reported claims apart from your assessment | |
| Deliverables with code | | finish check (below) |

`python .agents/skills/mri-research-workflow/scripts/write_check.py --help` lists every flag; each FAIL line
says what to fix. Fix the files, never the checker, and run it again. `NOTHING CHECKED` (exit 2): no check ran.

## Rules for every write-up, review and plan

1. **Definitions are literal.** Apply each definition the task gives to every record or entry IN CODE (one row
   per record with the fields the definition uses and the decision). Add no criteria and drop none.
2. **Schemas are exact**: key names, vocabulary spellings, one value versus a list, integers. An endpoint
   `unit` is the measurement unit (ms, 1/s, mm²/s, %), never the unit of analysis.
3. **Numbers come from files**: compute in code, keep one ledger, write prose from it with the same rounding;
   no new statistics unless asked. Units and precision as the task states.
4. **Claims match the evidence**: a CI including 0 is reported as no difference detected; exploratory results
   are labelled as such in every clause; no causal or clinical claim beyond the design.
5. **Citations are closed**: only supplied keys or record IDs; a record supports a statement only if it states
   that fact itself.
6. **Limits**: word limits count every token; `--words` warns above 90 % of the limit. Quotes are one contiguous
   verbatim passage.

## Study statistics (`scripts/study_stats.py`, tested; `--api` lists them, `--api NAME` prints arguments, units and return value)

| Need | Function |
|---|---|
| Two groups | `two_sample_t` (pooled or Welch t, CI, p, pooled SD, Hedges g), `auc`, `subject_bootstrap` |
| Paired | `paired_difference` (t CI, Cohen's dz), `bland_altman` |
| Repeatability | `repeatability` (wSD with chi-square CI, wCV, RC), `icc(data, form)`, `icc_ci(data, form)` (F-based CI, all six forms): pass the same `form` to both, their defaults differ |
| Sample size | `n_per_group`, `n_paired` (normal or exact t), `sd_of_differences`, `inflate_for_loss`, `combined_fraction`, `n_total_unbalanced` |
| Cutoffs | `threshold_on_dev`, `balanced_accuracy` |

The statistical unit is the subject (or the unit the plan names), never the voxel: 1-D inputs hold one value per
subject, 2-D inputs are subjects x sessions, `ci`, `alpha`, `power` and loss arguments are fractions (0.95, not 95);
a NaN, another shape or a percent value raises `ValueError`, and a degenerate input (constant differences, a table
that looks transposed, a cutoff that does not beat chance) returns its value with a warning: read it. Fix every
setting, threshold and cutoff on development subjects and apply it unchanged to held-out subjects; the study's
analysis plan overrides these defaults.

## Finish check (every task with files to deliver)

    python .agents/skills/mri-research-workflow/scripts/finish_check.py \
        --require <every deliverable name the task lists; for a kind of script, your actual files> \
        --brief <every file that came with the request: the statement and any specification or protocol file> \
        --json <file.json>:<every entry the request names for it: key1,key2=LOW..HIGH> \
        --rerun "python <entrypoint> <documented arguments with {inputs} and {out}>" --inputs <input folder> \
        --check "<end check of the unit; here the write_check.py call of the route row>" \
        [--range FILE:LOW:HIGH] [--expect <files the rerun must write>] \
        [--inputs-alt <second input folder>] [--rtol <x>]

| Last line | Exit | Meaning |
|---|---|---|
| `ALL PASS (<n> check commands, <m> unit-and-scale values; names compared with <k> request files)` | 0 | no FAIL and no open item |
| `INCOMPLETE: <open items>: <what to add>` | 2 | the delivery was not found wrong, but the check could not vouch for the named part: complete the call, or report that part as not checked. Items: `ACCURACY NOT CHECKED` (no `--check` passed), `NAMES NOT COMPARED WITH THE REQUEST` (no `--brief`), `<k> FILE NAMES OF THE REQUEST NOT DELIVERED`, `ENTRIES OF <k> JSON FILES NOT COMPARED WITH THE REQUEST` (no `--json` item) |
| `FIX THE FAIL LINES (<n>)` | 1 | fix them in the delivery, run the check again |
| `NOTHING TO CHECK` | 2 | the call names no deliverable |

Two kinds of result check. `--check "CMD"` checks accuracy: the end check of the unit, or a command of your own that
compares the result with an expected value (closed form, simulated case with known parameters, independent
estimate) and prints one `PASS` or `FAIL` line per comparison. `--range` and `--json KEY=LOW..HIGH` test unit and
scale only (a map with its values at the wrong positions has the same median).

`--brief` takes every file of the request, not one of them: a name that only the specification file holds is not
compared otherwise. Every required JSON file takes a `--json` item: open the request again and list every entry it
names for that file (not those of the file you wrote); `--json FILE:` only if it names none. Deliver every listed
output, scripts and the helper modules they import included, directly in the delivery folder (the folder the task
names, else the workspace root). Without code, leave out `--rerun` and `--inputs`. `--help` is the manual of
either checker: run them, do not read their sources. `--range` and the comparison of delivered arrays with the
rerun read arrays with numpy (nibabel for NIfTI) of the checking interpreter, else of `--python`. A standalone
single-file entrypoint takes tested helpers, once per module, with
`python .agents/skills/mri-research-workflow/scripts/inline_helpers.py <module.py> <functions> --into <entrypoint.py>`.

Citations: [reading list](references/reading-list.md).
Project notes (only with `.mrfoundry/INDEX.md`): [project memory](../mri-research/references/project-memory.md).

