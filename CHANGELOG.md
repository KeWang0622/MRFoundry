# MRFoundry changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Repair round: helpers that return the right result, checks that can fail, texts that fit one read

Skill versions stay 0.14.0 until a release is cut. A call that worked in 0.14.0 returns the same value unless that value
was wrong; those calls are listed under "Changed results". A guard raises only on malformed input (NaN, a wrong layout,
too few samples, a percent where a fraction is required, a unit error where the result depends on the absolute unit).
A call that looks suspicious but is well formed keeps its 0.14.0 value and warns.

**Every skill**

- `python <module>.py --api <function>` prints the contract of a helper: arguments with units and axis order, return
  value, conventions. `--api` alone lists every function with its first sentence. Read that, not the source.
- Every `SKILL.md` fits one read (at most 8,000 characters): a route table with one card per quantity
  (`references/card-*.md`, at most 4,000 characters each), the checks that hold for the whole unit, and the finish block.
- Each unit ends with a check that looks at the result and can fail: `check_exported_seq.py --spec` for a sequence file,
  `mrfoundry_rawrecon.py --recon-check` for a reconstruction, `recover_check.py` for a T2 / T2*, T1 or ADC map. They run
  through `finish_check.py --check "<command>"`.
- The "Before you finish" call of every unit passes `--brief <every request file>`, a `--json` item for a JSON
  deliverable (fourth round, below) and a check command: the unit's end check, or for hardware and image analysis a
  check of the caller's own against an analytic case or a case with a known answer.

**Delivery layer (`mri-research-workflow`)**

- `finish_check.py` no longer fails a correct delivery on its rerun: it keeps the workspace `.venv`, accepts a relative
  `--python`, copies helper modules delivered next to the entrypoint, creates `{out}`, reaches the inputs copy under the
  folder's own name, never copies into the inputs and removes its folder.
- Its last line says what was checked, with one exit status each: `ALL PASS (<n> check commands, <m> unit-and-scale
  values; names compared with <k> request files)` (0) when no line failed, a `--check` command passed, `--brief` left no
  file name of the request undelivered and (fourth round, below) every required JSON file has its `--json` item;
  `INCOMPLETE: <open items>: <what to add>` (2) when nothing was found wrong and
  the check cannot vouch for a part: accuracy not checked, names not compared with the request, file names of the
  request not delivered, or (fourth round, below) the entries of a required JSON file not compared with the request;
  `FIX THE FAIL LINES (<n>)` (1). A call with nothing to check and a usage error also exit 2;
  the first word of the last line tells them apart.
- New: `--check "<command>"`: the end check of a unit, or a command of the caller that compares the result with an
  expected value and prints one PASS or FAIL line per comparison (a check that prints only NOT CHECKED lines is no FAIL
  and no check command). `--brief FILE ...`: every file that came with the request (statement and any specification
  or protocol file); the file names in them are compared with the delivery and the inputs. Patterns, URLs and
  placeholders in angle brackets are not names; a name that is only the value of an option in a quoted command is
  listed in a NOTE and not compared. `--not-asked NAME ...` states a name the request does not ask to deliver; the
  last line repeats it. `--json FILE:KEY=LOW..HIGH` and `--range FILE:ARRAY:LOW:HIGH` (also for `.npz`) test unit and
  scale: they are counted in `ALL PASS` and do not replace a check command; `NOT CHECKED range` for a map without
  `--range`. `--inputs-alt`, `--rtol` (delivered outputs are compared with the rerun: WARN, FAIL with `--rtol`).
  Repeated flags keep every item; one quoted argument with several items counts as several.
- `inline_helpers.py --into` keeps one block per module and leaves the entrypoint unchanged when it does not parse.
- `study_stats.py`: malformed input raises a `ValueError` that names the argument; degenerate input (constant
  differences, a table that looks transposed, a cut-off that does not beat chance) returns its value with a warning;
  `icc` and `icc_ci` accept `'ICC(2,1)'`; `roi_auc_by_subject` takes the documented dict.
- `write_check.py`: `NOTHING CHECKED` (exit 2) when no check ran; `--trace` reads JSON text values.

**Quantitative MRI (`quantitative-mri`)**

- Diffusion: `adc_fit(..., noise_sigma=, n_channels=)` fits the signal power with the noise floor in the model;
  `background_sigma`, `floor_correct`, `fit_fixed_basis` and `calibrate_basis` take `n_channels` for root-sum-of-squares
  images; `fit_tensor_lls` checks that the directions determine the tensor, fits S0 without a b = 0 volume and has
  `weighted=True`; new `tensor_scalars`; gradient tables in the 3 x n layout of a `.bvec` file are accepted by every
  converter.
- Diffusion, noise floor: `floor_correct(..., averaged=)`: `True` for the root of a mean power over a region or repeats,
  `False` for single voxels (a warning with the measured cost of a log fit afterwards and the call to use instead), not
  stated: a warning that asks for it; the returned values are unchanged. An averaged curve takes the `sigma` of ONE
  voxel, not divided by the root of the number averaged: the docstrings of `calibrate_basis` and `fit_fixed_basis`, the
  diffusion cards and the test example now say so (0.14.0 implied the divided value, which leaves the curve uncorrected).
  Plausibility bounds of a diffusivity map are given in mm²/s and in µm²/ms. New tests: the three numbers of the 3 sigma
  rule of `adc_fit`; the ASL helpers apply the partition coefficient exactly once.
- Spectroscopy: new `combine_coils`, `eddy_current_correction`, `preprocess_svs`, `basis_from_peaks` (each peak with its
  shift and number of protons); the documented chain is coil combination, alignment, average, eddy-current correction,
  fit, water reference. `water_amplitude` stops its fit at the noise floor;
  `water_referenced_concentration(unit='molal')`; `lcm_fit(restarts=)` returns `converged` and warns when its search
  stops short of a minimum.
- Relaxometry: `fit_inversion_recovery` phases complex data on the principal axis of each voxel's samples;
  `fit_monoexp(floor='power')`; `fit_dictionary(n_channels=, interpolate=, chunk=)`; `epg_cpmg` accepts arrays;
  `ir_signal(tr=)`.
- ASL and DCE: `fit_asl_multidelay` tries an arrival time only where two or more delays see signal; ASL helpers raise
  for times in milliseconds and efficiencies in percent; `fit_tofts(t_aif=, hematocrit=, delay_grid=, time_unit=)`;
  `fit_tofts_linear` accepts image-shaped input.
- Water-fat and QSM: `fit_fat_water` no longer swaps water and fat on noiseless data or where the field passes half the
  alias period, returns `residual` and `r2s_at_grid_edge`, and has the six-peak spectrum as default arguments;
  `imaging_frequency_mhz` wherever a field strength is taken; `qsm_lib`: `b0_dir_from_affine`, `run_pipeline(affine=)`
  returns `field_ok`; `qsm_lib.py --selftest` exits 1 on FAIL and prints the susceptibility scale.
- New `recover_check.py`: plants a known map in a copy of the inputs (only the signal array is replaced, at the values
  of the delivered map), reruns the delivered entrypoint and reports orientation, unit or scale factor, bias against the
  stated `tol_rel`, and whether the result follows the protocol file.
- Cards: tensor, ADC and fractions, ASL, DCE, relaxometry, water-fat, QSM, spectroscopy, recovery check.
- `SKILL.md`, check "Validate with an independent forward model": the simulation has the feature width against the
  sampling step, the noise level and the region size of the data at hand; expected values come from the definition,
  not from the pipeline; a method that agreed with the measured data is replaced only after a test on those data.
  Water-fat card: the step from k-space to images names `ifft2c`; a range on a map is called unit and scale.

**Reconstruction (`mri-reconstruction`)**

- `sense_cg` and `nufft_least_squares`: a call without regularisation weight and without iteration count stops at the
  lowest estimated image error and prints the iteration; a call that states either value is unchanged. For `sense_cg`
  the estimate counts the error of fitted coil maps as well as noise (one variance per coil and ring of k-space radius,
  read from the residuals; `noise_var` states the noise variance). It targets the complex error over the whole matrix;
  the docstring names where it stops early or late (11 of 448 simulated acquisitions) and why a magnitude error against
  a reference from the same acquisition has its minimum at a later iterate.
- New `noise_bandwidth(noise, passband)`: noise spectrum along the readout and noise-equivalent bandwidth relative to
  the sampling bandwidth, from a noise scan. `scale_noise_covariance` takes `noise_bandwidth_ratio` and
  `imaging_bandwidth_ratio` (default 1: unchanged); the dwell ratio alone holds for a receiver filter that is flat over
  the sampled band.
- `coil_maps_from_acs` returns 0 where the calibration image is under its floor (1e-3 of its maximum), so that
  `sense_combine` of noise-free zero-filled data no longer blows up in the background.
- New `recon_check` and `--recon-check`: fails on a wrong orientation and on an image worse than the reference
  (zero-filled) image of the same data. `orientation_check` names a missing fftshift as a shift and handles transposed
  non-square images.
- `grappa_from_mask` raises instead of returning k-space with holes and fills centre-square calibration masks;
  `sampling_pattern['regular']` is true to the mask.
- `pseudo_replica(per_component=True)` returns the SD of one real component, the `noise_sigma` of the fit helpers.
- Off-resonance: sign convention and time origin stated; a field map from the image phase pairs with `phase_sign=+1`
  (tested across units with `fieldmap_multiecho`); unit checks on k, field of view and time (`check_units`);
  new `kspace_support`, `field_smoothing_residual`.
- `rank_reconstructions(regions=, match=)`; `sense_combine` and `snr_units_image` accept [coil, echo, y, x] with one map
  set; layout errors name the expected layout (`check_layout=False` skips the guard).
- Trained-network rules moved to `references/card-trained-networks.md`.
- `sense_combine` and `snr_units_image` warn when the input looks like centred k-space (more than half of its energy
  in the central eighth of each image axis); the returned values are unchanged. The docstring derives the criterion
  and names what it misses (k-space with noise energy near or above the signal energy, objects under 7 voxels,
  k = 0 away from the array centre) and its false alarm (a point-like object at the centre of the image).
- `SKILL.md`, check "Validate with an independent forward model": as in the quantitative unit (noise level, feature
  width against the sampling step and region size of the data at hand; expected value from the definition; compare on
  the regions that are reported; test a change on the data before replacing a method that agreed with them).

**Sequence design (`pulse-sequence-design`)**

- The family builders are library functions: `python mrfoundry_seqlib.py build FAMILY --out file.seq name=value ...`
  writes a spoiled gradient echo (Cartesian or radial), inversion-recovery gradient echo, balanced SSFP, spin echo, CPMG
  train or EPI together with `file.spec.json`, the expectations for `check_exported_seq.py --spec file.spec.json --strict`.
  Each builder meets the requested TE, TR, TI and echo interval within 1 us or raises with the shortfall. `cpmg` takes
  its echo interval and crusher area as required arguments.
- New parts and timing helpers: `Timeline`, `reach_interval`, `fill_block`, `hard_pulse`, `refocusing_blocks`,
  `radial_spoke`, `phase_encoding`, `line_loop`, `dummy_count`, `slice_fwhm`, `shortest_trapezoid`, `shortest_readout`,
  `through_slice`, unit conversions.
- `check_exported_seq.py`: one spec file (`--spec`, `--spec-template`); last line `VERDICT: PASS`, `VERDICT: FAIL` or
  `INCOMPLETE: <names>` (`--strict` exits 2 while an expectation that applies to the file is missing). Rules that need no
  flag: receive phase follows the excitation phase, spin echo on the k-centre crossing, through-slice dephasing at the
  echo. With `--matrix --fov`: step, reach and centre for any trajectory and every grid line of a Cartesian file; with
  `--max-gap` the largest arc between neighbouring spokes of a radial file or the largest spacing between neighbouring
  turns of a spiral (NOT CHECKED for trajectories without such a measure). TE is read where the sampled path passes
  k = 0. Timing items (TE, TR, TI, `--te-half-tr`): with `--time-tol`, PASS within it and FAIL beyond; without it, PASS up
  to 1 us, no verdict up to one block raster of the file (`NOT CHECKED time_tol`, `INCOMPLETE`, `--strict` exits 2;
  `--not-required time_tol` turns it into a WARN), FAIL beyond. Each item names the tolerance that was applied. Event
  times, the band and the gradient continuity tolerance use the raster times stated in the file. `VERDICT: PASS` names
  the expectations that were waived. In a multi-slice file `TE = TR/2` is judged against the TR per slice.
- `slice_selective_excitation(use='refocusing', center_shift > 0)` warns with the imbalance of the slice gradient about
  the RF centre, in 1/m and in cycles across the slice (the return values are unchanged).
- Correct files no longer fail: saturation pulses, multi-slice TR, a spoiler on any axis, crushers next to diffusion
  lobes, radial files with `--matrix`.
- Simulator: `setup_koma_julia.sh` takes a lock and writes `koma_status.json`; `python mrfoundry_seqlib.py --sim-status`
  reports ready / installing / failed / not started without starting Julia.

**Hardware and index (`mri-hardware`, `mri-research`)**

- `fieldmap_multiecho`: the closest echo pair sets the unambiguous range, `max_abs_hz` widens it for uneven echo times,
  zero magnitude returns 0; the docstring states the sign, phase(TE) = phi0 + 2 pi f TE.
- `shim_currents(max_abs=, delta_currents=, as_json=)` with an optimality report for `total_abs_limit`;
  `roemer_combine(snr_units=True)`; `prewhiten`; `b1_rms(period_s=)`; `time_averaged_sar(outside=)`;
  `iec_sar_limits('first')` holds the first-level local limits; new
  `thermal_noise_vrms`, `cascade_noise_figure`, `voxel_world_coords(frame=, rotation=)`, `circle_path(normal=)`.
- `mri-research`: image-analysis rows state that no tested helper ships and name the standard tool with the calls that
  settle its conventions; DICOM geometry section; the agents pointer names one `SKILL.md` and one card.

**Repository**

- `validate_repo.py` checks the reading budgets, the shared `--api` block, that route rows and call forms name real
  functions, parameters and scripts, that third-party imports are named in the skill's text, and that skill text does not
  speak about a test set. New CI job runs every `skills/*/scripts/test_*.py` on Python 3.10 and 3.12 with pinned
  packages. CONTRIBUTING gains the rules for helpers, checks and their text.

**Changed results** (calls that return another value than in 0.14.0; each old value was wrong)

| Call | 0.14.0 | Now |
|---|---|---|
| `finish_check.py` rerun in a workspace with `.venv` | FAIL (`No module named ...`) | rerun with the workspace interpreter |
| `finish_check.py` without a `--check` command that passed, or without `--brief` | `ALL PASS`, exit 0 | `INCOMPLETE: ...`, exit 2: no FAIL line, the last line names what to add |
| `paired_difference(a, a)['p']` | 0.0 | 1.0 |
| `adc_fit`, `fit_tensor_lls`, voxel with a non-positive sample | fit of log(1e-12) | NaN, counted in a warning |
| `fit_monoexp`, `fit_dictionary`, voxel of zeros | T2 1e6; first dictionary entry | NaN |
| `fit_inversion_recovery`, complex data, longest TI near the null | T1 up to 22 % low | within 1 % |
| `fit_asl_multidelay`, voxels of noise | CBF in the thousands | bounded; one delay with signal returns NaN |
| `fit_fat_water`, noiseless data | water and fat swapped in part of the voxels | none; `field_hz` modulo 1/dTE for uniform echo spacing |
| `water_amplitude`, water at the noise floor inside the window | up to +60 % | within 1 % |
| `sense_cg(ksp, mask, sens)`, `nufft_least_squares(...)` without weight and count | 50 / 200 iterations | stop at the lowest estimated error |
| `orientation_check`, half-FOV shift | `transpose` | `identity` with the shift |
| `pseudo_replica` with a `[ky]` mask | mask applied along kx | along ky |
| `grappa_from_mask`, lattice line missing or random mask | k-space with holes | `ValueError` |
| `add_epi_readout` | echo intervals alternate by one dwell or more | equal; line period one raster step longer |
| `split_interval`, remainder within 0.5 us of a block raster | off by up to 10 us | within half an RF raster |
| `check_exported_seq.py`, timing 1 us to one block raster off the request, no `--time-tol` | FAIL, or PASS where 1e-5 of the request exceeded the deviation | no verdict: `NOT CHECKED time_tol`, `INCOMPLETE` |
| `check_exported_seq.py`, file written on other raster times than 10 us | timed against 10 us | timed against the raster times of the file |
| `check_exported_seq.py --te-half-tr`, TE up to 10 us off TR/2; multi-slice file | PASS; spacing of all excitations taken as TR | follows `--time-tol`; TR per slice |
| `sense_combine` with maps of `coil_maps_from_acs`, noise-free data | background up to 200 times the image | 0 where the calibration image is under the floor |
| `check_exported_seq.py`, missing slice rephaser, receive phase not following RF, missing grid lines | PASS | FAIL |
| `fieldmap_multiecho`, zero magnitude or uneven echo times | NaN; values folded | 0; range set by `max_abs_hz` |
| `iec_sar_limits('first')`, local 10 g entries | 10, 10, 20 W/kg (normal mode) | 20, 20, 40 W/kg |
| `qsm_lib.py --selftest` on FAIL | exit 0 | exit 1 |

Two voxels each of two shipped water-fat test cases change, toward the simulated value. The unit guards (times in
milliseconds where seconds are required, efficiencies in percent, field strength in MHz) raise where 0.14.0 returned a
number scaled by a power of ten.

**How the repairs were chosen and checked.** The defects were found by probing every helper against closed forms and
independent forward models, and by reading how coding agents used the package on public MRI task families. The lessons
that come from failure classes seen in those families are: the finish check's rerun and last line; one read per
`SKILL.md`; `--api`; sequence builders as library functions with a spec; the checker's timing, slice and sampling
rules; the spectroscopy chain; noise-floor handling in fits; the field-map sign and the route from a field map to the
off-resonance correction; noise-sample layout and prewhitening; the default behaviour of the iterative
reconstructions; the fMRI row of the index (slice-timing reference, onsets after dropped volumes, serial correlation).
Each is implemented as general practice with a synthetic test that fails on 0.14.0. The builders were given written
instructions, with trial code and probe scripts of some of the analysts named below, and no task files or
transcripts of runs; the coordinator of the rounds, who had compared values with the task texts, had the records
of those analysts from the first round on and, from the third round on, had read runs, also wrote lines in every
round (among them edits before and after the readers' findings, the finish blocks of the unit texts, and the
files outside the skill folders). Each instruction
of this round had a head written by the
coordinator of the round and, below it, items written by analysts, some of whom had read records of runs on those
families; the items were passed on without their evidence, not restated. More than half of the items, as they
stand in the instructions, state a defect as what an agent does with the package, a few speak of runs outright,
one quotes counts of runs, and one names a file that requests of those families ask for, as the fixture of a
test; items of several instructions prescribed content that a reader then matched to a task family, among it a
lookup by group names and a fixture with a coil count, a coverage measure, the wording and the method of a timing
test of the sequence library, a check value of the tensor helper, and a verdict on the scale of the QSM self-test (each was changed or
removed, see below); other content that the instructions prescribed and that a reader matched to a task family
stays, among it checks that the readers classed as textbook or general practice that tasks also test. New
thresholds on a measured quantity have no default unless their derivation is stated or the default is that of the 0.14.0 function that the new function extends or calls; at least one limit of another kind has a new default without a derivation, the size of the inputs that the finish check copies for its rerun (`--max-input-gb`), and the run time that the recovery check allows repeats the default of the finish check.

A second round then went through the maintainers' list of known defects of 0.14.0 item by item, with probes on both
versions by a reader who had built neither. It repaired what the first round had left open or made worse: the timing
verdict without a tolerance (the first round had turned a FAIL into a WARN that still ended in `VERDICT: PASS`), the
raster times of the file, the noise-floor correction of single voxels, the noise-equivalent bandwidth and the default
stop of `sense_cg`; and three defects found on the way (the fixed tolerance of `TE = TR/2`, the noise value of an
averaged curve, coil maps under the floor). Each has a test that fails on 0.14.0 and on the first round. Not repaired:
no default reading of a regional endpoint is named in the sequence instructions (a built-in reading would be a guess);
`nufft_least_squares` keeps the first-round stop and was not examined with a model error; the release files (security
note, citation date, tags) are unchanged.

A third round came from reading runs of a coding agent that had the first round installed, on the public task
families and on new instances of them. Three things were seen and repaired as general practice. Deliveries lacked a
file that only a specification file of the request named, while the finish check said `ALL PASS`: the names in every
request file are now compared with the delivery, and the last line is `INCOMPLETE` until they are. `ALL PASS` followed
a range test on a map whose values were wrong: a range now counts as unit and scale, and `ALL PASS` needs a check
command. An estimator that agreed with the measured data was replaced after a simulation that did not resemble those
data: the forward-model check now ties the simulation to the data at hand. The helper that combines coils warns on
k-space input. These lessons come from failure classes seen in the evaluated families. The builders again were given
written instructions, with the defects restated, and no task files or transcripts of runs. The instruction for the
finish check also described the form in which a request often comes, said what agents in long sessions, most calls
of the check and agents' reports of its last line had done and that two wrong maps had passed a range test, held a
table of how earlier runs with the first round had ended, with the number whose delivery was right, and named one file name
that it was not to use as an example; the instructions of two other units said how the forward-model check had
been used. The reader of request files was then replayed on the public request
files by the coordinator of the rounds, who had written none of its code; two command-line forms it misread were restated to its builder as
syntax, and no rule was added for the phrasing of those files. One cost is known: a request that offers a choice
between file names lists names that a correct delivery does not hold, and the check reports them until they are
delivered or waived with `--not-asked`.

Independent readers compared the lines that the first round added in the skill folders with the public task texts,
unit by unit; lines added to two units after their reading, the last edits of the round and the files outside the
skill folders were not read by such a reader. In the lines they read, the readers found defaults equal to a task
tolerance, among them two that were kept, one of which 0.14.0 already had and a reader of the second round recorded again. One computation had the form of an acceptance test
of three task families: a coverage measure in the sequence checker. It was removed and replaced by the two textbook
measures named above. Under the same rule the readers recorded three more things: the method of the timing test named above, which was replaced, and two notes on three helpers that stay, one on two helpers whose docstrings now cite a general source and one on a helper that returns numbers and no verdict. Fixture values and example names that the readers found to coincide with a task value in the same role were moved, except
some that the coordinator of the rounds decided to keep and some that the readers recorded without asking for a
change; a
few wordings that followed a task's phrasing were reworded, a lookup of proton-group names was replaced by numeric
counts with a citation, and a verdict band without derivation was dropped from the QSM self-test. The changed lines were
read a second time. The reports of the readers list what they found and not every fixture of the added tests, so a fixture without a line in a report was not shown to differ from every task. One such fixture of a first-round test was found later not to meet rule 3 of `CONTRIBUTING.md`; it was replaced after the confirmation run described below, in one test file, and a further reader compared the new fixture with the files of the public task families, and found no number of it equal to a task value in the same role, though not every number clear of one by its reading; the values of the new fixture were chosen with the results of that comparison. Two of the shipped builders, `cpmg` and `epi`, build sequence types that evaluated task families
also ask for; both existed as test fixtures in 0.14.0, are importable now, and leave the design under a task's own
limits to the user. A gain on those families is evidence that the repairs work there, not of benefit on unseen task
types.

The lines of the second round were read the same way by three readers who had built none of it; lines of two units that were changed after their reports were not read again as a set. They found no
computation or wording of a task. Fixture
values and seeds of the new tests that the readers found equal to a task value in the
same role, or within about 10 % of one, were moved, except where a reader judged a group of values as a set and
asked for no change; a source was added for coil maps that carry no value where
there is no signal; the origin of the 1 us pass edge of the timing items is stated. Content that 0.14.0
already had and that sits close to task content was listed for the maintainers, and nothing was changed on account
of these lists in either round: text, fixture values, defaults, names of example outputs and of arguments, a phrase
list and search patterns of the writing checker and one of its options, statistical helpers, two reconstruction
helpers and items of the sequence checker. The repairs of these rounds changed code of several of these helpers;
what the readers listed predates this work.

The lines of the third round were read by three more readers who had built none of it, and the lines changed after
their reports were read a second time, except one range of a test fixture that was replaced after that reading. They found no computation, tolerance or wording of a task, and no file name
of a task outside the test fixtures. Names and values of new test fixtures that equalled a task's name or value in the
same role, or lay close to one, were replaced: file names and keys of fixtures, a file-name pattern, the option names of command
fixtures, and four values of a simulated coil array. The builder of the finish check had been told one file
name not to use as an example, because task requests require it; what else its instruction said of requests and of
earlier runs is stated above. One reader saw
that a step of the water-fat card, as reworded in this round, could be read as discarding k-space samples; the card
and the reconstruction text now name the helper that removes readout oversampling. That misreading is a known wrong
variant in an evaluated family, so this line counts among the lessons informed by those families.

### Cleanup: one style, repeated code written once, behaviour unchanged

No call, printed line, exit status or number changes in this part, and every docstring (the `--api` text) is the same
character by character. The exceptions are listed at the end.

- Helper scripts and tests are formatted with `ruff format` (one statement per line, code within 100 characters) and
  pass `ruff check`. Both run in CI (`style` job, configuration `ruff.toml`). Before: 1,731 lines held several
  statements, and the lint found 1,056 items. The formatting step leaves every syntax tree as it was.
- Code that was written twice is written once: the conjugate-gradient loop of `sense_cg`, the walker for nested values
  and the repeated numerics of the workflow helpers, repeated expressions of the sequence library, fixtures of the
  sequence tests, the harness of the quantitative tests (`_testkit.py`). The package does not get smaller by this (232,089
  tokens of Python after, 234,413 before): little of it was repeated. The `--api` block stays in every helper module,
  because a skill folder installs alone.
- A private top-level name has one meaning in the package. Four had two, and `inline_helpers.py` refused to copy the
  helpers of those modules into one entrypoint. The validator checks it (rule 13).
- The validator finds the `--api` block in the syntax tree. It searched for the text, which a formatter changes.
- Tests: imports at the top and by name, no line that reports success before the last check has run, and a test that
  needs an optional tool prints `NOT CHECKED` with the reason. CI lists those lines.

Each folder was compared with the code before the cleanup, call by call and command line by command line, by its
builder and again by a reader who had written none of it. What differs, on input that no documented call produces:
non-finite or degenerate arrays give the same values with another number of numpy warnings; under Python 3.12 the JSON
nesting at which `write_check.py` reaches the recursion limit moves by one or two levels (near 990); the set that
`source_numbers` returns is equal and may iterate in another order; a traceback of an uncaught exception may show one
more frame.

### Defects found while old and new code were compared

- `finish_check.py`: the printed lines no longer depend on the order in which a folder lists its files or on the hash
  seed. Where several files fit, a check takes the first by name (a hit in the root first, then each folder before its
  subfolders), and a line lists them by name. In 0.14.0 the file named in `PASS environment record:`, the module found
  below `.agents/` and the first of several files of one name could change between two runs on one project.
- `inline_helpers.py`: an assignment to an attribute of a function (`f.__defaults__ = ...`), the names of a tuple
  assignment and the functions that a constant names come with the function that needs them. A function that needs a
  name which the module binds with a `for`, `with`, `try` or `if` statement or with `NAME += value` stops the call
  (exit 1, nothing written); 0.14.0 wrote an entrypoint without that name. No helper of the package stops. Not copied,
  as before: `NAME[key] = value`, a call such as `LIST.append(...)` at top level, `async def`.
- `validate_repo.py`: a tree without `README.md` or `CITATION.cff`, a `skills.sh.json` of another form and a skill
  folder without `SKILL.md` give error lines (0.14.0: a traceback), and the lines come in one order on every file
  system. Rule 13 reads the names of a tuple assignment too. Still a traceback: a tree without `skills/`, a file that
  is not UTF-8, a link to nothing.

### Fourth round: the entries of a JSON deliverable, one iteration count for a series, a checker crash

The tree of the rounds above was compared with 0.14.0 on new instances of evaluated task types. On one task type it
passed fewer runs than 0.14.0, and the runs showed two causes in the package. The example calls of the finish check
had lost the `--json` item that the 0.14.0 manual carried, so a JSON deliverable that lacked entries of the request
ended in `ALL PASS`. And the automatic stop of `sense_cg` was taken image by image for images that then entered one
fit. Both are repaired below as general practice; these lessons come from failures seen in runs of evaluated task
types. The builders were given the two defects restated in general terms, not the runs; the
instruction for the finish check also said that a request often names the entries of a JSON deliverable, that such
entries had been written late and from memory and were then missing or renamed, and that most calls had passed
such entries with 0.14.0 and few with the tree of the rounds above. The builder of the finish check was also told
names that no new line may contain, because task requests name them.

**Confirmation before this tree was published.** The tree with this round was compared once more with 0.14.0, on
further new instances of the same task types, with the rule for publication written down before the runs: more runs
pass with it, and no task type is harmed by the package (a task type that lost runs was read). Both held, and the
task type that had lost runs before gained. Three things this comparison does not show: an effect on sequence design
(its coding agent passed no sequence task with either version); an effect of the crash repair of
`check_exported_seq.py` below (predicted before the runs, not seen in them); and a benefit on task types that the
package has not seen. After the comparison, one fixture of the tests of the sequence checker was replaced (see the first round above); no helper, check or skill text changed, so the published tree, once the workflow file named in the pull request is on the branch, differs from the compared tree in that test file and in this changelog.

**Delivery layer (`mri-research-workflow`)**

- `finish_check.py` does not vouch for a JSON deliverable whose entries nobody compared with the request. A name given
  to `--require` that ends in `.json` (in any letter case) and for whose file the call has no `--json` item is an open
  item: the line `NOT CHECKED entries of <files>: open the request again and add --json FILE:<every entry it names for
  FILE, comma-separated>, taken from the request and not from the file (--json FILE: if it names none)`, and, in a run
  without a FAIL line, the last line `INCOMPLETE: ... ENTRIES OF <k> JSON FILES NOT COMPARED WITH THE REQUEST: ...`
  (exit 2). `--json FILE:` states that the request names no entries for the file; a NOTE line and the end of the last
  line repeat it, unless another item gives entries for that file. An item is for the file that its path leads to
  after `.`, `..` and symbolic links are resolved, so `./FILE`, the bare name of a file in a folder, an absolute path
  and a path through a symbolic link are the same file (a hard link is another file). A required name stands for the
  file it leads to at the end of the call, after the rerun and the check commands. An item whose path leads to another
  file of that base name is not for the required one, and a file required under two names is one open item. An entry
  name that holds `/` and is no path into the file is looked up as written at the top level (`Hz/pixel`). A JSON file
  that only the rerun writes, or that is not given to `--require`, is not an open item. The check cannot tell entries
  taken from the request from entries copied from the file: its lines say where to take them from.
- The finish call of every unit and the agents pointer carry a `--json` item for a JSON deliverable
  (`--json <file.json>:<entries the request names>`; the workflow unit spells out the form of the entries), the
  example call of the manual carries one (`--json summary.json:slope,intercept`), and the usage line names the flag.

**Reconstruction (`mri-reconstruction`)**

- `sense_cg` without `lamda` and `n_iter` chooses its stop per image, so images that enter one fit carried different
  amounts of regularization. In 168 simulated series (8 echoes fitted to T2, 6 b-values fitted to a diffusion
  coefficient, 7 inversion times fitted to T1; two objects and coil sets, R 3 and 4, noise 0.5 to 4 % of the first
  image) the fitted quantity had a median error of 3.0 to 4.9 % with a stop per image and of 2.0 to 3.8 % with the
  median of the printed stops, rounded down, for all images. Most of the gain is the lower iteration count: the stop
  of the first image for all images gains little or nothing, and an `n_iter` far above the stops is worse than a stop
  per image. The printed line, the docstring and `references/raw-data.md` now say that such images take ONE `n_iter`,
  the median of their printed iterates rounded down. No new argument; the returned image is the same. Limits: in 8 of
  203 compared cells, all of them biases of compartments in the b-value series (fine structure at 2 to 4 % noise
  most), the common stop is worse than a stop per image; a line is printed once per text, so with `noise_var` stated
  images with the same stop share one line (the rule still gains: 2.3 to 4.0 % against 3.2 to 5.0 % on 44 series)
  and a second series of the same process prints nothing new; time courses were not measured. For a region or an
  endpoint of your own, `rank_reconstructions` remains the way to choose. `nufft_least_squares` showed no such loss
  on 24 radial series; its text is unchanged.

**Sequence design (`pulse-sequence-design`)**

- `check_exported_seq.py`: a spin-echo file in which no gradient of the crusher axis follows the last refocusing pulse
  ended in an `IndexError` (the item is new since 0.14.0). The crusher item now FAILS and reports a moment of 0 after
  the pulses. Found when the cleanup compared old and new code call by call, not in a run.

**Changed results**

| Call | 0.14.0 | Now |
|---|---|---|
| `finish_check.py --require <names with a JSON file>` without a `--json` item for that file (an item for another file of that base name, or for a hard link of the file, is none) | `ALL PASS`, exit 0 | `INCOMPLETE: ... ENTRIES OF <k> JSON FILES NOT COMPARED WITH THE REQUEST: ...`, exit 2, also for a file that does not parse (with an item: the FAIL `unreadable JSON`); in a run with a FAIL line only the `NOT CHECKED entries of ...` line is new |
| `finish_check.py --json FILE:` or `--json FILE` (no key) | `PASS FILE: keys present` | `NOTE FILE: no entries compared, stated that the request names none for it (--json FILE:)`; the last line ends `; no entries named in the request: FILE`; this round does not change the exit status of the call |
| `finish_check.py --json FILE: FILE:KEYS` (both items for one file) | `PASS FILE: keys present` and the lines of the second item | the lines of the second item only |
| `finish_check.py --json FILE:a/b` for a file with the top-level entry `"a/b"` and no entry `b` inside `a` | `FAIL FILE: missing keys ['a/b']`, exit 1 | `PASS FILE: keys present (a/b)`; with `=LOW..HIGH` the number is tested (0.14.0 has no range form) |

### Regrouping and documentation

- Regroup the skills into three MR units along the measurement chain. `pulse-sequence-design` (sequence design) is unchanged.
  `mri-reconstruction` now covers k-space to image, classical and trained: it takes the rules and references of
  `deep-learning-recon`. New `quantitative-mri` holds every image-or-spectrum-to-quantity step: the mapping helpers of
  `mri-reconstruction` (`qmri_fit.py`, `fatwater_lib.py`, `qsm_lib.py`), all of `diffusion-mri`, and the spectroscopy helper
  (`mrs_lib.py`) from `mri-research`. `mri-research` becomes an index; its subject notes move to the skill that owns the
  subject. `mri-research-workflow` and `mri-hardware` keep their content. No helper code changes; rule text is carried over
  and each rule keeps the reach it had. The agents pointer now tells an agent to read the skill of every stage a task
  passes through. New text covers the hand-over between reconstruction and quantitative MRI: which images and which noise
  value cross it, where the fit for an endpoint error lives, the k-space step for bipolar echoes, helpers of two modules in
  one entrypoint, and `--range` for maps only.
  Paths that change: `.agents/skills/mri-reconstruction/scripts/{qmri_fit,fatwater_lib,qsm_lib}.py`,
  `.agents/skills/diffusion-mri/scripts/*` and `.agents/skills/mri-research/scripts/mrs_lib.py` are now under
  `.agents/skills/quantitative-mri/scripts/`.
- Add a scientific-discovery research agenda and an editable research brief, connecting MRI hypotheses, controlled experiments, independent validation and reviewed self-improvement; distinguish current task evaluation from proposed method-improvement and discovery studies.
- Present MRFoundry as an extensible AI-for-MRI research package; document researcher-guided self-improvement through project memory and reviewed skill contributions, with a sequence-timing example and evidence-oriented PR guidance.
- Simplify public documentation around installation, skills, tutorials and contributions; consolidate release history in this changelog.
- Add the blue-and-ivory MRI mascot to repository logos and icons.

## [0.14.0] — 2026-10-31: deliverable layout, half-pulse RF centre, robust QSM field map

- All skills 0.14.0. mri-research-workflow: deliver every listed output, scripts and the helper modules they
  import included, directly in the delivery folder (no `scripts/` subfolder unless the task
  names it). `finish_check.py` FAILS a required name inside a subfolder (`--nested-ok` when the task names that
  path) and a required script whose imported local module lies in another folder or only under `.agents`, and
  NOTEs code left in subfolders; for a generic item (a kind of script) the actual files go in `--require`.
- pulse-sequence-design: the UTE half-pulse row now plays each half pulse on the slice-gradient plateau with its
  centre on its last sample and cancels the remaining slice-gradient area with one ramp-down lobe before the ADC (a
  pulse that continues into the ramp-down peaks where the slice gradient is nearly 0). `check_exported_seq.py` always measures the slice-select gradient at
  the centre of each selective RF pulse as a fraction of its maximum during the pulse
  (`rf_centre_slice_gradient_fraction_min`) and fails below 10 %. Endpoint guidance: compute reported endpoints with the code that
  measures the delivered image and state the reading of an ambiguous region rule; one script per stage in the
  workspace root.
- mri-reconstruction: `qsm_lib.multiecho_field_hz` defaults to `method='spatial'`: the shortest echo difference is
  unwrapped inside the mask only (`mask_unwrap`, least squares on wrapped neighbour differences of mask voxels, then
  made congruent with the data), later echoes temporally. The old Laplacian default spread errors from noise-only
  regions and steep fields into the brain (deep local-field correlation 0.43 against 0.94 on a test head with longer
  echo spacing and an oblique anisotropic grid). New self-check `phase_misfit_fraction` (returned by
  `run_pipeline`; field must reproduce every echo phase and not jump by 1/(2 dTE) between neighbours) and
  `qsm_lib.py --selftest --shape --voxel --b0-dir --b0 --te` to test the chain with the data's own acquisition.

## [0.13.0] — 2026-10-31: sampling requirements, exact timing and KomaMRI replay

- All skills 0.13.0. pulse-sequence-design: `centered_readout` and `add_epi_readout` take `oversample` and `extra`
  (readouts that cover an interval with samples beyond both ends and a step below the gap limit; exactly n samples
  put the end samples on the interval ends, and the 6-digit amplitudes of a .seq move them inside about half the
  time) and `adc_shift` (sub-raster k = 0 sample time); `slice_selective_excitation(center_shift=)` and
  `split_interval` hit TE/TI/TR within the RF raster where `fill_delay` leaves up to half a block raster;
  `kspace_grid(drop_off_grid=True)` for oversampled lines; `simulate_with_koma(backend='julia')` with
  `koma_sim.jl` and `setup_koma_julia.sh` (lean Julia 1.10 + KomaMRICore install inside the workspace when the
  komamripy install stalls; same signal as komamripy in the test); `replay_check` and
  `relative_difference_up_to_phase` re-simulate the delivered file and compare; documented and tested
  KomaMRI sign convention (never conjugate). The MRzero fallback is removed from the guidance. Checker: TE/TR/TI
  tolerance 1 us by default (`--time-tol`, several `--tr` intervals), `--kx-cover`/`--max-gap` interval coverage
  with a margin, oversampled readouts accepted by the grid check, 3D `--matrix NX NY NZ`, `--line-repeats` and
  `--n-adc` (dummy repetitions with an ADC), acquisitions with and without ADC, and gradient continuity at block
  and event boundaries (arbitrary gradients with extrapolated first/last values). Tests include an independent
  integration of the trapezoids in the .seq text. `--rf-dead-time`, `--rf-ringdown-time` and `--adc-dead-time`
  check dead times inside each block. The family table adds MP-RAGE (same timing in every cycle, null checked by
  simulation with the actual spoiling), TSE phase-encode rewinding, UTE half-pulse pairs and spin-echo diffusion
  (equal crushers in every volume, steady state before the first volume, equal signals without diffusion weighting).
- mri-research-workflow: `write_check.py --claims` with `--trace`/`--ids` FAILS claim records whose source field is
  not an entry of the source data; write-results asks for one record per source entry; write-proposal: controls
  supported only by records whose analysis varies the factor, sample-size inputs printed per record and matched
  to population, protocol and endpoint unit.
- mri-hardware: size the design from the safety limit before building; simulated signals via KomaMRI with the
  replay check. mri-research tool setup: lean KomaMRI install instead of a different simulator.

## [0.12.0] — 2026-10-31 (evaluated, not released separately): writing checker, study-design statistics and fixes from held-out trials

- All skills 0.12.0. mri-research-workflow: new `write_check.py` (+ test, standard library): word limits,
  closed citation sets (.bib keys or corpus record IDs; DOIs, URLs and author-year citations fail), verbatim
  review quotes filed under the right paragraph, IDs mentioned in the report, claim ledger against the texts
  (every number in each listed text, same rounding, no-difference phrase in the sentence of a CI that includes
  0, interpretation consistent with the CI, exploratory label in every clause, percentage points), task language
  rules (`--require-in`, `--forbid-in`, word lists read from task.json), numbers traceable to the source with unit
  conversions, JSON numbers stated in the prose, and prose schemas (keys, lists, integers, vocabularies).
  Four short procedures (`write-results.md`, `write-review.md`, `write-proposal.md`, `plan-sample-size.md`)
  replace the long route to the paper-writing guide for these tasks; SKILL.md lists six rules for every
  write-up. `study_stats.py` adds `icc_ci` (F-based CIs for all six ICC forms, checked against psych::ICC),
  `two_sample_t` (pooled or Welch, Hedges g), `n_per_group`, `n_paired` (normal or exact t),
  `sd_of_differences`, `inflate_for_loss`, `combined_fraction`, `n_total_unbalanced`. `inline_helpers.py` (+ test) copies
  tested helpers with their dependencies into a one-file entrypoint. `finish_check.py` asks for an environment
  record only when code is delivered. Description covers write-ups, reviews and proposals.
- mri-reconstruction: `sampling_pattern` and `grappa_from_mask` (R, offset and ACS read from the mask; a
  hand-derived R was wrong in a held-out run), `sense_combine`, `rank_reconstructions(metric=)` for endpoint-based
  selection, noise-floor model in `fit_monoexp(noise_sigma=, n_channels=)` (RSS T2 bias +16 % -> -0.5 % in the
  test), EPG dictionary built with the sample's T1, `asl_effective_efficiency` (background suppression) and
  `slice_delays`; new `fatwater_lib.py` (+ test): multi-peak water-fat separation with common R2*, field-map choice
  regularized by a smooth field (prevents swaps in isolated high-fat regions), common-phase real amplitudes and
  T1/flip-angle corrected PDFF, tested on 0-100 % vials at 1.5 T and 3 T; `mrfoundry_reconlib.py` adds
  `offres_encoding`, `offres_least_squares` (exact off-resonance model for spiral/EPI) and `smooth_field`
  (local-plane normalized convolution, exact for linear fields at edges); deep-learning-recon notes that a
  classical candidate tuned to zero regularization is zero filling.
- diffusion-mri: shells for ADC/DTI come from the study or task model (the former "b <= 1000" default made
  entrypoints fail on other schemes); `adc_fit` uses every b-value unless `bmax` is given.
- pulse-sequence-design: checker `--crusher-range` (spin-echo crusher moments in cycles/m on both sides of
  every refocusing pulse), `--safety` (B1+rms, B1 peak, gradient rms, ramp PNS from the exported file with
  limits) and margin warnings within 2 % of a limit; CPMG builder in the tests; Pulseq units stated.
- mri-hardware: routes safety numbers of exported sequences and off-resonance correction; design-with-margin
  rule. deep-learning-recon: catalogue moved to `references/methods-and-frameworks.md`; endpoint-based tuning;
  manuscripts routed to mri-research-workflow.
- Every helper module prints `--api` without importing numpy.

Motivated by held-out A/B trials (skill-hurt and both-fail cases); no task instance values.

## [0.11.0] — 2026-10-31: lean retrieval, finish check and tested helpers

- All skills 0.11.0: SKILL.md files rewritten as short route tables (task -> one helper or reference),
  silent-error checks and a single "before you finish" command; detail moved to on-demand references
  (mri-reconstruction `raw-data.md`, `bart-sigpy.md`, `quantitative-maps.md`; pulse-sequence-design
  `tools-and-families.md`; mri-hardware `landscape.md`; diffusion-mri `preprocessing-and-models.md`). Shared
  boilerplate removed; tool setup is read only when an install fails; every helper module prints its API with
  `--api`; descriptions shortened (catalog 5.4 KB -> 3.2 KB). SKILL.md total 88 KB -> 36 KB.
- mri-research-workflow: `finish_check.py` (+ test): required deliverables in one folder, environment
  record, clean-folder rerun of the entrypoint, JSON keys, map-median unit ranges.
- mri-reconstruction: `qmri_fit.py` adds exact piecewise-linear Tofts convolution and grid fit
  (`conv_exp_pwlinear`, `fit_tofts`), SPGR signal-to-concentration, ASL general kinetic model with explicit
  time origin and multi-delay fit, M0 finite-TR correction, order-independent ASL pairing, Rician-aware
  dictionary matching; `mrfoundry_rawrecon.py` adds SNR units, dwell-time noise scaling, coil maps from ACS,
  reconstruction ranking by simulated error, orientation check; new `qsm_lib.py` (+ test): Laplacian/temporal
  field estimation, PDF and V-SHARP, CG and TKD dipole inversion, synthetic head, analytic-sphere kernel test.
- mri-hardware: absolute shim currents with acquisition currents, `bounded_lsq_kkt` optimality check,
  `voxel_world_coords`, `fieldmap_multiecho`.
- pulse-sequence-design: `add_epi_readout`; checker `--epi` (TE to the train's k = 0 sample, echo spacing,
  kx error by line parity); simulator fallback to MRzeroCore when KomaMRI warm-up stalls.
- mri-research: `mrs_lib.py` (+ test): spectral registration, linear-combination fit, water referencing.

Motivated by A/B development trials (skill-hurt and both-fail cases); no task instance values. On six new held-out
tasks (spectroscopy, ASL, CEST, fat-water, EPI diffusion, fMRI; interim), 0.11.0 completed more paired trials
than 0.9-0.10 and than the agent without skills.

## [0.10.0] — 2026-10-30: detail checks, tested pipelines and study statistics (not released separately)

- pulse-sequence-design 0.10.0: `check_exported_seq.py` classifies excitation/inversion/refocusing pulses and checks
  TE, TR, TI, spin-echo refocusing timing and CPMG phase, quadratic RF spoiling or 0/180 phase cycling with receive
  phase, balanced moments per TR, inversion and post-readout spoilers, slice selection, Cartesian sampling and
  hardware limits (compact PASS/FAIL output; tests cover spoiled GRE, inversion-recovery GRE, bSSFP and spin echo,
  each with failing variants). New tested `example_pipeline.py` (build, check, waveforms, KomaMRI simulation of the
  export, archive, standalone reconstruction, orientation check, report); `kspace_grid` and `plot_waveforms`
  helpers; fast-path and per-family checklists; description covers simulation and relaxometry studies.
- mri-reconstruction 0.10.0: `qmri_fit.py` (+ test): mono-exponential, 3-parameter inversion recovery with
  polarity restoration, VFA, dictionary fits; Ernst, inversion-recovery and bSSFP (Bloch fixed point) signals.
- diffusion-mri 0.10.0: `adc_fit` with an explicit b-range (conventional b <= 1000) and `fixed_compartment_fraction`;
  biomarker-study checklist.
- mri-research-workflow 0.10.0: `study_stats.py` (+ test): subject-level AUC, subject bootstrap CIs, ICC(3,1),
  wCV/repeatability coefficient, development-only thresholds.
- All skills 0.10.0.

Motivated by development failure modes and token sinks (turn count) in A/B evaluations; no held-out task content.


## [0.9.0] — 2026-10-29: evaluation-driven detail guidance (not released separately)

- pulse-sequence-design 0.9.0: verify the exported sequence (realized TE/TR, slice-selective
  excitation and width, wrapped quadratic RF spoiling with matching ADC phase, sampling) and
  `scripts/check_exported_seq.py`.
- diffusion-mri 0.9.0: signal-fraction and diffusivity-spectrum models (well-posed models,
  recovery tests, noise floor); description now covers ADC and RSI-type studies.
- mri-research-workflow 0.9.0: check deliverables against the requested interface.

- Tested helper libraries: pulse-sequence-design `scripts/mrfoundry_seqlib.py` (+ `test_seqlib.py`),
  mri-reconstruction `scripts/mrfoundry_reconlib.py` (+ test), diffusion-mri `scripts/spectrum_fit.py`
  (+ test), mri-research-workflow `scripts/check_deliverables.py`.
- All skills 0.9.0: run the skill's tests or a small upstream example, start slow installs in the
  background, work from local skill content first, write each stage as one checked script;
  project memory only for ongoing projects.

Motivated by detail-level failures and token/time sinks in development A/B evaluations; no task content.

## Unreleased

### Changed
- Rebrand the collection as **MRFoundry**, with a two-tone vector logo, updated repository/install/citation links, and the renamed interactive tutorial. Existing skill identifiers stay compatible.
- Rename the canonical project notebook to `.mrfoundry/`; migrate legacy `.mri-research/` notebooks without overwriting notes, and update managed agent entrypoints in place. Conflicting dual notebooks stop migration for reconciliation.

- Replace the unavailable Berkeley time-optimal gradient software page with the official SigPy implementation reference, retaining original-method credit.

## [0.8.0] — 2026-10-07

- Replace failing software-index and COBIDAS site links with the upstream gradient archive and committee/report sources.

- Add evidence-first paper-writing guides for MICCAI, MRM, JMRI and IEEE TMI, with official policy sources, a paper-plan template, reviewer-response template and a clearly labeled illustrative diffusion study.
- Make cross-skill and repository-index links usable from standalone skill installations by linking to canonical repository paths.

- Use the open-access manuscript and canonical DOI routes for MoDL and diffusion tensor references after PubMed and publisher responses failed CI link validation.

- Replace metric-first reconstruction evaluation with task-specific evidence planning; clarify data-consistency limits, independent validation and original-source attribution, with a guide informed by Haldar’s 2026 editorial.

- Add a central paper/textbook index and annotated, skill-local reading lists for all seven skills.

- Expand DWI/DTI guidance, EPI and DENSE sequence references, and journal/conference selection and literature summaries (MRM, MICCAI, ISMRM, CVPR and related venues).

- Add project-local `.mri-research/` memory: scoped preferences, environments, evidence-linked lessons and experiment logs, with a non-overwriting initializer and optional CLAUDE.md/AGENTS.md entrypoints.

- All seven skills now own official tool discovery, dependency installation and smoke testing; add a shared setup guide and require established scientific implementations instead of homemade substitutes.

- Link to the hosted interactive MRI research presentation; generated deck HTML is kept outside this skills repository.

### Changed
- Compact README header with a transparent mascot beside the wordmark, replacing the large black-background image.

### Added
- A 3D-style MRI mascot illustration, displayed in the README, with its generation prompt and provenance in `assets/`.

## [0.7.0] — 2026-09-22

A second adversarial multi-agent review round, this time with every consequential
claim checked against a primary source (Crossref, PyPI, the GitHub/Codeberg APIs)
rather than taken from a reviewer's word. The headline finding: **BART moved to
Codeberg** and the GitHub repository is archived, so the repo's central execution
dependency was pointing at a frozen tree.

### Fixed — correctness (found by verification, not opinion)
- **BART now points at its active home**, https://codeberg.org/mrirecon/bart
  (docs https://mrirecon.codeberg.page/), everywhere it appears; the archived
  `github.com/mrirecon/bart` mirror is labelled as such.
- **`ecalib` two-map bug.** `bart ecalib` returns **two** ESPIRiT map sets by
  default, so `pics` emitted a soft-SENSE image with a size-2 MAPS dimension — a
  silent wrong answer. `bart_recon.sh`, the hub, and `mri-reconstruction` now all
  pass `-m1` and explain why (and note that `-r 24` is already BART's default).
- **Non-Cartesian calibration used the wrong NUFFT.** Gridding for ESPIRiT now
  uses the **inverse** NUFFT (`nufft -i`); the adjoint (`-a`) leaves sampling
  density in the data and biases the coil maps.
- **EPI is Cartesian.** The docs no longer imply EPI needs a trajectory/NUFFT; it
  needs ramp-sampling regridding plus Nyquist-ghost/phase correction upstream.
- **`bart_recon.sh` hygiene:** refuses to overwrite an existing output, writes
  intermediates to `mktemp` scratch and cleans them up on exit, and prints the
  output dimensions so a stray MAPS dimension is visible.
- **Raw-data ingest was wrong in two places.** `bart twixread` needs `-A` (or
  explicit `-x/-y/-z/-c/-s/-n`); `cfl.py` ships in BART's `python/` directory and
  is **not** on PyPI (the `bartpy` package there is an unrelated decision-tree
  library); and `bart ismrmrd` only exists when BART is built with `ISMRMRD=1`
  (the Makefile defaults to `ISMRMRD=0`).
- **MaRCoS was miscredited.** The system paper is Negnevitsky V, et al.,
  *J Magn Reson* 2023;350:107424 (doi:10.1016/j.jmr.2023.107424); Guallart-Naval
  et al. is the multi-site benchmarking paper (*NMR Biomed* 2023;36(1):e4825).
- **SPIRiT was described as the SENSE/GRAPPA bridge** — that is ESPIRiT. SPIRiT is
  GRAPPA generalized to enforce calibration consistency everywhere, with no
  explicit sensitivity maps.
- **`mridc` is archived** (read-only since Apr 2024) and its author redirects to
  **ATOMMIC** (https://github.com/wdika/atommic); all three mentions updated.
- **Papers with Code has been retired** — paperswithcode.com now redirects to
  Hugging Face Papers; the workflow agent says so instead of linking a dead index.
- **SPM is no longer "SPM12"** — development moved to github.com/spm/spm with
  calendar versioning (25.01.02 stable, 26.01 in RC), which is not path- or
  script-compatible with SPM12.
- Removed a garbled GE parenthetical (the `GEHealthcare` org has no public repos)
  and a private note that had leaked into `foundations.md`.
- Dropped a stray trailing whitespace and pinned down Tarquin's status (source at
  `martin3141/tarquin`, no commits since 2021 — dormant, baseline only).

### Added
- **The SNR cost of acceleration**, which the repo previously never quoted: a
  g-factor section (`SNR_accel = SNR_full/(g·√R)`), noise prewhitening / optimal
  coil combination (Roemer 1990), and pseudo-replica SNR for GRAPPA/ESPIRiT/
  nonlinear recon where `g` has no analytic form (Robson 2008). The recon agent is
  now required to report it.
- **Structured low-rank split into its three distinct ideas** — SAKE
  (block-Hankel, inter-coil dependency), LORAKS (limited support + phase, plus
  P-LORAKS), ALOHA (annihilating filters) — each with its own citation.
- **SMASH** (the k-space ancestor GRAPPA generalizes) and a fuller
  **partial-Fourier** entry with the real-image/Hermitian caveat (Noll 1991).
- **Controlled aliasing, properly separated:** CAIPIRINHA (multi-slice and 2D),
  blipped-CAIPI for SMS-EPI, and Wave-CAIPI for 3D.
- **Dixon/IDEAL untangled:** IDEAL is the species decomposition, graph cuts solve
  the *field map* and its water/fat swap ambiguity, and quantitative PDFF needs a
  multi-peak fat model with simultaneous R2\*.
- **ASL needs a kinetic model:** the subtraction image is not CBF (Buxton 1998),
  plus PCASL/PASL/VSASL, the post-labeling delay, the consensus implementation
  (Alsop 2015), and ASLPrep.
- **QSM dipole inversion** is the ill-posed step (zero cone in k-space) — review
  and MEDI citations, with a note on why two pipelines disagree.
- **MRSHub** (https://mrshub.org) as the MRS community index, and a full citation
  for HFS-SDE diffusion recon.
- **Explicit, bidirectional hand-offs** in every expert skill, so trained recon,
  classical recon, acquisition design, hardware, and image analysis each have one
  unambiguous owner. The hub now states that **it** owns image-level analysis
  (fMRI/GLM, BIDS, DICOM/NIfTI, FreeSurfer, segmentation, registration) — no
  sibling skill covered it, and the hub's description didn't trigger on it.

### Changed
- The hub description now fits the **1024-character limit** skill validators
  enforce (it was over) and includes the analysis triggers it was missing.
- All seven skills are on version 0.7.0 (previously five were still on 0.1.0).

### CI
- `validate_repo.py` now enforces what this round had to catch by hand:
  description length ≤ 1024, one source of truth for the version across all seven
  skills + `CITATION.cff` + README, frontmatter `name` matching its directory, and
  routing-table rows that resolve to real files.
- New **freshness** job: flags linked upstreams that have been archived, renamed,
  or moved (this is what would have caught the BART migration), and checks that
  every PyPI package and DOI the repo names actually exists.
- Pinned the third-party ShellCheck action to a commit SHA.

## [0.6.0] — 2026-09-22

More tools across sequence design and hardware/RF, a multi-agent red-team
improvement pass, and stronger CI + branch protection.

### Added
- **Sequence design:** gradient/trajectory optimization (GrOpt, Lustig
  minTimeGradient, safe_pns_prediction), GIRF (MRI-gradient/GIRF, GIRFReco.jl),
  Pulseq ecosystem (TOPPE for GE, pulseq-CEST, MR-Physics-with-Pulseq), more
  simulators (JEMRIS, MRiLab, sycomore, EPG-X, MRzero-Core), and RF design
  (pulpy, Spectral-Spatial-RF-Pulse-Design, Multiband-RF, kpTx).
- **Hardware / RF:** coil design (CoilGen, pyCoilGen), EM/SAR (MARIE, mariepy,
  CoSimPy, scikit-rf), B0 shimming (Shimming Toolbox), the MaRCoS ecosystem
  (marcos_client/server, marga, ocra-pulseq), GPA-FHDO, MRI4ALL, and OSI² ONE
  (with the correction that OSI² code lives on GitLab).
- **Reconstruction:** CG-SENSE and partial-Fourier/homodyne. **Quantitative:**
  fat–water (Dixon / IDEAL / PDFF / R2*) and CEST.
- **CI:** a committed `validate_repo.py` (frontmatter + registry↔folder
  consistency) and a "skills CLI detects all skills" job.

### Changed / Fixed (multi-agent red-team pass)
- `mri-reconstruction`: `bart_recon.sh` now states its assumptions (Cartesian,
  coils on dim 3, ACS required), adds an explicit **trajectory path** for
  non-Cartesian data instead of silently FFT-ing it, and the docs no longer
  overclaim ("just works" → scoped to Cartesian; non-Cartesian needs a
  trajectory). Named the real `.cfl` conversion mechanisms.
- Rescoped the `mri-research` hub description to orientation/routing so it no
  longer over-triggers and collides with every expert.
- Foundations: disambiguated ISMRM "MR Academy" (dropped the unrelated
  "MRIcademy" brand). Bumped the hub and `skills.sh.json` to 0.6.0 — note this
  release claimed to have "aligned all version numbers", but the five expert
  skills were in fact left on 0.1.0; that was corrected in 0.7.0.

### Governance
- Branch protection on `main`: PRs must pass the CI status checks before merge.

## [0.5.1] — 2026-09-19

Industry-standard hardening (no skill-content changes).

### Added
- Community health: `CODE_OF_CONDUCT.md` (Contributor Covenant 2.1),
  `SECURITY.md`, issue templates, and a pull-request template.
- CI (`.github/workflows/validate.yml`): validates `skills.sh.json` and every
  SKILL.md's frontmatter, runs ShellCheck on the helper script, and link-checks
  all Markdown (tolerant of publisher bot-blocks) on each change and weekly.
- `.editorconfig`.

### Fixed
- Repointed the README stars-badge link to the repo home (the `/stargazers` path
  returned 404 to link checkers).

### Verified
- Full link sweep across every file: 172 URLs return 200; the remainder are
  publisher pages that bot-block (403/429) but load in a browser.

## [0.5.0] — 2026-09-19

Added an end-to-end **research-workflow** agent that shepherds a project from
idea to a published paper.

### Added
- `skills/mri-research-workflow/` — orchestrator/assistant for the full research
  lifecycle (literature → hypothesis → experiment design → running experiments →
  analysis → figures/tables → manuscript → submission/rebuttal). Venue-aware for
  **CVPR / MICCAI / NeurIPS / MRM**, with template and reproducibility pointers
  (cvpr-org/author-kit, Springer LNCS, MRM LaTeX class, Papers with Code,
  CLAIM/COBIDAS). Hands off to the expert agents.

### Changed
- `skills.sh.json` adds a "Research workflow" group; README and the hub SKILL.md
  list the new agent. Version 0.5.0.

## [0.4.0] — 2026-09-19

Turned the repo into a multi-agent MRI **team**: five specialized, installable
expert skills alongside the generalist hub, with the reconstruction agent made
**actionable** (it runs BART/SigPy).

### Added
- `skills/mri-reconstruction/` — actionable reconstruction agent (ESPIRiT +
  PI/CS via BART/SigPy) including a runnable `scripts/bart_recon.sh`.
- `skills/diffusion-mri/` — diffusion MRI (DTI/DKI/NODDI, topup/eddy, CSD,
  tractography; MRtrix3, DIPY, FSL, AMICO, TractSeg, QSIPrep).
- `skills/pulse-sequence-design/` — Pulseq/PyPulseq, KomaMRI, RF/SMS design, and
  Siemens (IDEA/ICE) / GE (EPIC/Orchestra) / Philips (Paradise) sequence dev.
- `skills/deep-learning-recon/` — unrolled / self-supervised / diffusion recon,
  DIRECT/fastMRI/mridc, evaluation & hallucination caveats.
- `skills/mri-hardware/` — low-field, open-source consoles, coils, MR safety.
- `skills.sh.json` groups the hub and the expert team.

### Changed
- `mri-research` hub gains an "expert team" section pointing to the siblings
  (version 0.4.0). README documents the team and per-skill install
  (`--skill <name>` / `--all`).

## [0.3.0] — 2026-09-19

Deepened coverage (review-driven) and added a publishing reference.

### Added
- `references/publishing.md` — MR journals + author guidelines (MRM, JMRI, NMR in
  Biomedicine, MAGMA, IEEE TMI, Medical Image Analysis, NeuroImage, Imaging
  Neuroscience, Radiology), LaTeX templates/classes (MRM class, IEEEtran,
  elsarticle, Springer, Overleaf, arXiv), reporting/reproducibility standards
  (COBIDAS, CLAIM, TRIPOD+AI, ISMRM RRSG), and abstract submission.
- `sequences-and-trajectories.md` — acquisition-side acceleration & correction:
  SMS/multiband (Moeller 2010, Setsompop 2012, CMRR), B0 field mapping &
  distortion correction (FSL topup/FUGUE), B1 mapping, off-resonance correction,
  prospective motion.
- `recon-methods.md` — GRASP/XD-GRASP (motion-resolved), subspace/low-rank
  model-based qMRI, a denoising section (NORDIC, MP-PCA, Patch2Self), and an
  evaluation & image-quality-metrics section (SSIM/PSNR/…, DL-hallucination
  caveat, retired-leaderboard note).
- `analysis-processing.md` — quality control & motion (MRIQC, MCFLIRT), and a
  cardiac/body/MSK + radiomics section (pyradiomics; ACDC/M&Ms benchmarks).
- `data-and-formats.md` — ACDC and M&Ms cardiac datasets.
- `hardware.md` — a dedicated, non-clinical MRI safety section (ACR,
  MRIsafety.com, ISMRM).
- README Mermaid pipeline diagram.

### Changed
- `SKILL.md` routing and triggers extended (publishing, safety); version 0.3.0.

## [0.2.0] — 2026-09-19

Broadened from a reconstruction-focused reference into a **general MRI** research
hub, and switched distribution to the open `skills` CLI (`npx skills add`).

### Added
- `references/analysis-processing.md` — image analysis & processing: structural,
  functional, and diffusion MRI; segmentation and registration; DICOM/NIfTI/BIDS
  handling. Tools include FreeSurfer, FSL, SPM, AFNI, ANTs, fMRIPrep, nilearn,
  MRtrix3, DIPY, nnU-Net, TotalSegmentator, MONAI, Nipype, dcm2niix, nibabel.
- `references/quantitative-and-spectroscopy.md` — quantitative MRI (relaxometry,
  QSM, perfusion/ASL, MT) and MR spectroscopy (LCModel, Osprey, FSL-MRS, Gannet,
  qMRLab, SEPIA).
- `references/data-and-formats.md` — image-level formats (DICOM, NIfTI, BIDS) and
  image-level datasets (HCP, OpenNeuro, UK Biobank, ADNI, OASIS, IXI, BraTS) with
  access-term notes.
- `references/foundations.md` — canonical textbooks/handbooks (McRobbie,
  Westbrook, Bernstein *Handbook of MRI Pulse Sequences*, Haacke).
- `skills.sh.json` registry metadata for the `skills` ecosystem.

### Changed
- `SKILL.md` reframed around the full MRI pipeline (physics → acquisition →
  reconstruction → analysis → quantification) with an expanded routing table.
- Repository restructured to the `skills` layout (`skills/mri-research/`) so it
  installs with `npx skills add KeWang0622/MRFoundry`.
- README rewritten: MRI-first framing, `npx skills` install, working badges.

## [0.1.0] — 2026-09-19

Initial public release.

### Added
- `SKILL.md` navigator: core MR mental model, ground rules (link rot, dataset
  licenses, non-diagnostic scope, no copyrighted text), and a question →
  reference routing table.
- `references/foundations.md` — MR physics / k-space and where to learn
  (UC Berkeley EE225E, Stanford EE369B/C, Hornak, MRIquestions, ISMRM).
- `references/recon-methods.md` — landmark-paper reading list spanning parallel
  imaging (SENSE, GRAPPA, ESPIRiT, SPIRiT, NLINV), compressed sensing, low-rank
  and dynamic (L+S, k-t, structured low-rank), deep learning (VarNet, MoDL,
  E2E-VarNet, SSDU, AUTOMAP), diffusion / score-based recon, and MR
  fingerprinting; plus a "which method for which task" guide.
- `references/tools.md` — toolbox decision guide and usage patterns for BART,
  SigPy, MIRT.jl, MRIReco.jl, torchkbnufft, gpuNUFFT, mri-nufft, pygrappa,
  DIRECT, fastMRI, DeepInPy, TensorFlow MRI, and Gadgetron.
- `references/data-and-formats.md` — ISMRMRD and vendor raw formats (Siemens
  twix, GE P-file, Philips raw) with converters, plus open datasets (fastMRI,
  mridata.org, OCMR, SKM-TEA, Calgary-Campinas, CMRxRecon, M4Raw).
- `references/sequences-and-trajectories.md` — pulse-sequence programming
  (Pulseq/PyPulseq, vendor SDKs), trajectory design, and simulation (KomaMRI).
- `references/hardware.md` — MRI hardware and the open-hardware community
  (OSI², MaRCoS, OCRA, low-field, coils, gradients, safety).
- `references/literature-access.md` — literature/data APIs, API-key handling,
  and paper-search MCP servers.
- `references/radiology-primer.md` — MR image-contrast orientation (T1/T2/
  FLAIR/DWI), scoped strictly as non-diagnostic background.
- Project scaffolding: `README.md`, `LICENSE` (MIT), `CITATION.cff`,
  `CONTRIBUTING.md`, `.gitignore`.

[0.7.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.7.0
[0.6.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.6.0
[0.5.1]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.5.1
[0.5.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.5.0
[0.4.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.4.0
[0.3.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.3.0
[0.2.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.2.0
[0.1.0]: https://github.com/KeWang0622/MRFoundry/releases/tag/v0.1.0
