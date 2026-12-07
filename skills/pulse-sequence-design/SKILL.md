---
name: pulse-sequence-design
description: >-
  Read before designing, exporting or simulating an MRI acquisition: pulse
  sequences, RF and gradient waveforms, k-space trajectories (Cartesian,
  radial, spiral, EPI), Pulseq/PyPulseq files and Bloch simulation of the
  export. Prevents silent errors in realized TE/TR/TI and echo spacing,
  sampling and coverage requirements, spoiling and receive phase, gradient
  continuity, slice selection, steady state and delivered simulations that
  differ from a fresh simulation of the file. Ships tested builders, an
  exported-sequence checker, a KomaMRI replay check and an end-to-end example.
metadata:
  author: Ke Wang
  version: "0.14.0"
---

# MRFoundry: Pulse Sequence and Trajectory Design

Prototype vendor-neutrally with PyPulseq. The build script is a claim and the exported `.seq` is the evidence:
measure the export, simulate the export, reconstruct from the simulation of the export. Find your row, read its
card, then run the steps.

## Route

| Task | Use (`scripts/`) | Card (read before calling) |
|---|---|---|
| A sequence file of a shipped family: spoiled GRE (Cartesian, radial), inversion recovery, bSSFP, spin echo, CPMG, EPI | `python mrfoundry_seqlib.py build FAMILY --out file.seq name=value ...` (`build --list`) | [builders](references/card-builders.md) |
| Another sequence or a changed family: parts with anchor times, exact TE/TR/TI, units | `mrfoundry_seqlib.py`: `Timeline`, `reach_interval`, `split_interval`, `fill_block`, `slice_selective_excitation`, `hard_pulse`, `refocusing_blocks`, `centered_readout`, `radial_spoke`, `phase_encoding`, `add_epi_readout`, `line_loop`, `dummy_count`, `shortest_trapezoid`, `shortest_readout`, `mT_m_to_Hz_m`, `mT_m_s_to_per_m` | [parts and timing](references/card-parts-timing.md) |
| What each family must satisfy (spoiling, inversion recovery, spin echo and CPMG, bSSFP, EPI, UTE, diffusion), margins | | [family rules](references/card-family-rules.md) |
| Check the exported file against every requested parameter | `check_exported_seq.py`: `measure`; `--spec`, `--strict`, `--spec-template` | [checker](references/card-checker.md) |
| Simulator install and state, Bloch simulation of the export, replay check, gridding | `setup_koma_julia.sh`; `mrfoundry_seqlib.py`: `simulate_with_koma`, `replay_check`, `through_slice`, `kspace_grid`, `plot_waveforms` | [simulator](references/card-simulator.md) |
| End-to-end example to adapt: build, check, simulate, archive, reconstruct, replay, report | `python example_pipeline.py --out demo` | |
| One-file standalone build script | `python .agents/skills/mri-research-workflow/scripts/inline_helpers.py <module.py> <functions> --into <entrypoint.py>` copies the tested builders | |
| RF pulse design, SMS, time-optimal gradients, PNS, GIRF, other simulators, vendor SDKs | SigPy.RF, pulpy, GrOpt | only if needed: [tools and families](references/tools-and-families.md) |
| Physics and citations | | only if needed: [reading list](references/reading-list.md), [sequences and trajectories](references/sequences-and-trajectories.md) |

`python mrfoundry_seqlib.py --api` lists every function with its first sentence; `--api NAME` prints its contract
(arguments with units, return value, conventions): read that, not the source. Import with
`sys.path.insert(0, '.agents/skills/pulse-sequence-design/scripts')`.

## Steps

    S=.agents/skills/pulse-sequence-design/scripts

1. **Start the simulator install first**, once, in the background, from the workspace root (5-15 min):

       sh $S/setup_koma_julia.sh > koma.log 2>&1 &
       python $S/mrfoundry_seqlib.py --sim-status

   The status command answers in under 2 s without starting Julia: `ready` with the Julia binary and the project,
   `installing since N s`, `failed` with the last log line, or `not started`. A second install in the same folder
   refuses to start: wait for the first, and never search the disk for Julia. With komamripy installed
   (`pip install komamripy`), `backend='komamripy'` installs its own Julia at its first call instead. While the
   simulator installs, design checks (steady state, nulls, slice-axis dephasing) may use any quick simulation;
   only the delivered signal must come from KomaMRI.

2. **Build.** One command writes the file and the expectations it was built for (`sequence.spec.json`):

       python $S/mrfoundry_seqlib.py build --list
       python $S/mrfoundry_seqlib.py build cartesian_gre --out sequence.seq nx=64 te_s=0.005 tr_s=0.02 flip_deg=15

   It prints the realized TE, TR, TI, echo spacing and slice width. Each requested time is met within 1 us, or the
   command fails and names the shortfall in us. For a sequence no family covers, compose the parts in your own
   script and write the spec from `python $S/check_exported_seq.py --spec-template`.

3. **Check the export** until the last line is `VERDICT: PASS`:

       python $S/check_exported_seq.py sequence.seq --spec sequence.spec.json --strict

   Add every requested parameter the spec does not hold yet (limits of the study, `t1`, `max_gap`, safety limits);
   `INCOMPLETE` names what applies to the file and is missing. Pass the timing tolerance of the request as
   `time_tol`: without it a deviation between 1 us and one block raster gets no verdict. Fix the sequence, not
   the spec.

4. **Simulate the exact file you deliver** and save the samples as returned (x, y, z in m, T1, T2 in s, one
   entry per spin; it prints spins x ADC samples before the run and the seconds after):

       out = simulate_with_koma('sequence.seq', x, y, z, rho, T1, T2, backend='julia')

   KomaMRI gives sum(rho exp(-2 pi i k.r)) with pypulseq's k: never conjugate, rescale or reorder the samples.

5. **Replay check**, the last step before delivering: `replay_check(seq_file, delivered, x, y, z, rho, T1, T2)`
   simulates the delivered file again, prints a PASS or FAIL line and raises above 1 % difference. It does not
   test the sequence: an object at z = 0 passes with wrong slice selection, spoiling or crushers. Step 3 tests
   those; `through_slice` repeats an object through the slice when a simulation has to show them.

6. **Reconstruct and report.** Grid with `kspace_grid(samples, k, fov_m, n)` (`drop_off_grid=True` for
   oversampled lines), fit maps with `quantitative-mri/scripts/qmri_fit.py`, check orientation on a simulated
   asymmetric object. Report timing and safety values measured from the export (the checker's first line, a JSON
   record) and endpoint values from the delivered image, with the region definition of the request applied as
   written in every image dimension. One script per stage, in the workspace root.

## Before you finish

    python .agents/skills/mri-research-workflow/scripts/finish_check.py --require <every deliverable name> --brief <every request file> --json <file.json>:<entries the request names> \
        --rerun "python <entrypoint> <documented arguments with {inputs} and {out}>" --inputs <input folder> \
        --check "python .agents/skills/pulse-sequence-design/scripts/check_exported_seq.py <file.seq> --spec <spec.json> --strict"

Every listed output, build and simulation scripts included, goes in the folder the task names (else
workspace root), never in `scripts/`; name the actual scripts in `--require`. If the simulation could not
run, say so; never fabricate outputs.

## Setup and scope

- `pip install pypulseq matplotlib` covers the builders, the checker (numpy only) and
  `plot_waveforms`; komamripy only for `backend='komamripy'`. Worked calls of every helper: `test_seqlib.py`
  (`python test_seqlib.py`: under a minute, a stub replaces the simulator).
- Setup problems: [tool setup guide](../mri-research/references/tool-setup.md). Project notes (only with
  `.mrfoundry/INDEX.md`): [project memory](../mri-research/references/project-memory.md).
- Reconstruction: `mri-reconstruction`. Parameter maps: `quantitative-mri`. Hardware limits and safety:
  `mri-hardware`.
