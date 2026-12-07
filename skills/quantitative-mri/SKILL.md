---
name: quantitative-mri
description: >-
  Read before estimating, converting or reporting a physical quantity from MR
  images or spectra: diffusion (ADC, DTI/DKI, IVIM, NODDI, compartment or
  spectrum fractions, b-vector frames, tractography, diffusion biomarker
  studies), perfusion (ASL CBF and arrival time, DCE with extended Tofts),
  relaxometry (T1, T2/EPG, T2*, VFA), water-fat (PDFF, R2*), susceptibility
  (QSM) and MR spectroscopy (MRS alignment, fitting, water-referenced
  concentrations). Prevents silent errors in b-vector frames and vendor vector
  files, the b-range for ADC/DTI, uncalibrated or unstable fraction models,
  units, noise floor, timing origin, water-fat swaps and signal scaling. Ships
  tested numpy helpers and recovery tests. Starts from reconstructed images or
  FIDs; raw k-space: mri-reconstruction.
metadata:
  author: Ke Wang
  version: "0.14.0"
---

# MRFoundry: Quantitative MRI

Use the tested helpers below instead of re-deriving their maths. Find your row, read its card, then call.
From raw k-space, read `mri-reconstruction` as well: it forms the images and chooses the reconstruction by the
error of the map fitted here.

## Route

| Quantity | Use (`scripts/`) | Card (read before calling) |
|---|---|---|
| Diffusion: gradient tables, frames, tensor fit (DTI), FA/MD, b-values | `gradient_frames.py`: `read_fsl_bvecs`, `array_from_fsl`, `fsl_from_world`, `world_from_array`, `world_from_lps`, `bvals_bvecs_from_vectors`, `fit_tensor_lls`, `tensor_scalars`, `simulate_tensor_signal` | [tensor](references/card-diffusion-tensor.md) |
| Diffusion: ADC, noise floor, signal fractions, diffusivity spectra, IVIM-type fits | `spectrum_fit.py`: `background_sigma`, `floor_correct`, `adc_fit`, `fit_weights`, `fit_fixed_basis`, `calibrate_basis`, `fraction_below`, `stratified_recovery_test` | [ADC and fractions](references/card-diffusion-fractions.md) |
| Diffusion: preprocessing (denoise, Gibbs, topup/eddy), DKI, CSD, NODDI, tractography, QSIPrep | MRtrix3, FSL, DIPY, AMICO | only if needed: [preprocessing and models](references/diffusion-preprocessing-and-models.md), [DWI and DTI](references/dwi-dti.md) |
| ASL CBF and arrival time, single or multiple delays | `qmri_fit.py`: `asl_pairs_by_delay`, `slice_delays`, `asl_effective_efficiency`, `m0_finite_tr`, `asl_cbf_pcasl`, `fit_asl_multidelay` | [ASL](references/card-asl.md) |
| DCE: signal to concentration, extended Tofts | `qmri_fit.py`: `spgr_concentration`, `fit_tofts` | [DCE](references/card-dce.md) |
| T1, T2, T2* (R2* = 1/T2*; tissue with fat: water-fat row), VFA, dictionaries, multi-echo spin echo with B1 (EPG) | `qmri_fit.py`: `fit_monoexp`, `fit_inversion_recovery`, `fit_vfa`, `fit_dictionary`, `epg_t2_dictionary` | [relaxometry](references/card-relaxometry.md) |
| Water-fat separation, PDFF, R2* (multi-echo GRE, multi-peak fat) | `fatwater_lib.py`: `fat_offsets_hz`, `fit_fat_water`, `fat_fraction` | [water-fat](references/card-water-fat.md) |
| QSM: phase to field, background removal, dipole inversion, reference region | `qsm_lib.py`: `run_pipeline`, `b0_dir_from_affine` (`--selftest` with your acquisition must PASS) | [QSM](references/card-qsm.md) |
| MR spectroscopy (MRS; not diffusivity spectra): alignment, fit, water-referenced concentrations | `mrs_lib.py`: `preprocess_svs`, `lcm_fit`, `water_amplitude`, `water_referenced_concentration` | [spectroscopy](references/card-spectroscopy.md) |
| Coil combination and noise before a fit | `mri-reconstruction/scripts/mrfoundry_rawrecon.py`: `sense_combine`, `noise_covariance`, `prewhiten`, `snr_units_image`, `pseudo_replica` | `mri-reconstruction` |
| Fixed settings of a fitted model (nuisance values, spectra, fractions) | | only if needed: [model calibration](references/model-calibration.md) |
| One-file standalone entrypoint | `python .agents/skills/mri-research-workflow/scripts/inline_helpers.py <module.py> <functions> --into <entrypoint.py>` | |
| Group comparisons, repeatability, cutoffs | `mri-research-workflow/scripts/study_stats.py` | `mri-research-workflow` |

Import with `sys.path.insert(0, '.agents/skills/quantitative-mri/scripts')`; the coil and noise helpers need
`'.agents/skills/mri-reconstruction/scripts'` as well. `python <module>.py --api` lists every function;
`--api <function>` prints its contract (units, axes, returns, conventions): read that, not the source.
Worked examples: `scripts/test_<module>.py` (coil helpers: `mri-reconstruction/scripts/test_rawrecon.py`).
Never retype a helper: copy it with `inline_helpers.py`, called once per module with every name you need
(`--into` keeps one block per module).

## Checks for every quantity (your card adds its own)

1. **Write the conventions down first**: axis order, units and time origin of every input. Read protocol values
   from the file or sidecar.
2. **Validate with an independent forward model**: simulate known parameters through your exact timing (analytic
   signals) at your data's feature width against the sampling step, noise level and region size (state them);
   your pipeline must return the parameters on the regions you report. Expected values come from the
   definition, not the pipeline's code or conventions: its own transforms cannot reveal a sign, axis or timing
   error. If the simulation disagrees with a method that agreed with the measured data, test the change on
   those data (leave one sample out, or two estimators agreeing) before replacing it.
3. **Noise arguments.** `noise_sigma` (`sigma` in `spectrum_fit.py`) is the SD of ONE real noise component of the
   combined image (scalar or image-shaped map; 1 after `snr_units_image`, or from
   `pseudo_replica(..., per_component=True)` or `background_sigma`), not per coil. `n_channels`: 1 for a
   phase-preserving combination (`sense_combine`), the channel count for root-sum-of-squares (there: SD of one
   prewhitened channel). A power-averaged curve takes the SD of ONE voxel, not SD/sqrt(N).
4. **Standalone entrypoints** read every protocol value (matrix, coils, acceleration, delays, echo times,
   field strength, slice timing, frame times, scale factors) from the inputs; run them on a second simulated
   input with OTHER values (another acceleration, field strength or echo train).

## Before you finish

    python .agents/skills/mri-research-workflow/scripts/finish_check.py --require <every deliverable name> --brief <every request file> --json <file.json>:<entries the request names> \
        --rerun "python <entrypoint> <documented arguments with {inputs} and {out}>" --inputs <input folder> \
        --check "python .agents/skills/quantitative-mri/scripts/recover_check.py recover.json"

`recover_check.py --template decay|recovery|adc > recover.json` writes the declaration
([card](references/card-recover-check.md)).

Per delivered map add `--range <map file>:<low>:<high>` in the task's units (e.g. MD:
`0.0001:0.004` in mm²/s, `0.1:4` in µm²/ms). Tables and JSON files take no `--range`.

Put entrypoint and outputs in the folder the task names (else workspace root). Report numbers read from
the saved outputs.

## Setup and scope

- Use the workspace interpreter (`.venv/bin/python` if present) and `-m pip install` only missing packages;
  numpy and scipy cover every helper here (`recover_check.py` needs nibabel only for NIfTI files). Install DIPY,
  MRtrix3 or FSL only for steps that need them;
  [tool setup guide](../mri-research/references/tool-setup.md) if an install fails.
- Citations and background: [diffusion reading list](references/reading-list-diffusion.md),
  [quantitative maps](references/quantitative-maps.md),
  [quantitative MRI and spectroscopy](references/quantitative-and-spectroscopy.md). Project notes (only with
  `.mrfoundry/INDEX.md`): [project memory](../mri-research/references/project-memory.md).
- Raw k-space and SNR units: `mri-reconstruction`. Acquisition design: `pulse-sequence-design`. Field maps
  for shimming: `mri-hardware`. Image analysis: `mri-research`.
