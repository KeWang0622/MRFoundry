---
name: mri-reconstruction
description: >-
  Read before turning raw MR data into images: raw k-space (Cartesian, radial,
  spiral, EPI; twix, ISMRMRD, numpy), GRAPPA/SENSE, coil combination, noise
  prewhitening and SNR units, off-resonance correction, BART or SigPy; and
  before training, fine-tuning, applying or evaluating a neural network for
  reconstruction (unrolled and variational networks, self-supervised training
  (SSDU), score-based or diffusion-model priors, fastMRI, DIRECT,
  torchkbnufft). Prevents silent errors in encoding sign, acceleration
  pattern, orientation and noise covariance, and for trained networks
  train/test leakage, inconsistent normalization and masks, unfair classical
  baselines and metrics on the wrong region or scale. Ships tested numpy
  helpers. Parameter maps (T1, T2, water-fat, QSM, perfusion, diffusion) and
  spectroscopy: quantitative-mri. Manuscripts: mri-research-workflow.
metadata:
  author: Ke Wang
  version: "0.14.0"
---

# MRFoundry: MRI Reconstruction (k-space to image, classical and trained)

Use the tested helpers below, not your own maths; open only the row you need.

## Route

| Task | Use (`scripts/`) | Card (read before calling) | Read only if needed |
|---|---|---|---|
| Undersampled multi-coil Cartesian: pattern from the mask, GRAPPA, coil maps, CG-SENSE, prewhitening, coil combination, SNR units | `mrfoundry_rawrecon.py`: `sampling_pattern`, `grappa_from_mask`, `coil_maps_from_acs`, `sense_cg`, `sense_combine`, `prewhiten` | | [raw-data checklist](references/raw-data.md) |
| Non-Cartesian (radial, spiral): exact forward model, least squares (SigPy); off-resonance with a field map | `mrfoundry_reconlib.py`: `direct_dft`, `kspace_support`, `nufft_least_squares`, `smooth_field`, `offres_least_squares` | conventions: k is [..., (kx, ky)] in cycles/m, `fov_m` in metres, `t_s` in seconds from the excitation centre; a field map from `fieldmap_multiecho` (`mri-hardware`) needs `offres_least_squares(samples, kxy_cycles_per_m, t_s, fieldmap_hz, fov_m, phase_sign=+1)` | [raw-data checklist](references/raw-data.md#non-cartesian) |
| BART or SigPy pipelines; twix, ISMRMRD, `.cfl` files | `bart_recon.sh` | | [BART and SigPy](references/bart-sigpy.md) |
| Training, applying or evaluating a reconstruction network | `mrfoundry_rawrecon.py`: `sense_cg`, `coil_maps_from_acs`, `rank_reconstructions` (the classical baseline) | [trained networks](references/card-trained-networks.md) | [methods, frameworks and data](references/learned-methods-and-frameworks.md) |
| Parameter maps from the images (T1, T2, T2*, water-fat, ASL, DCE, QSM, diffusion) and spectroscopy | `quantitative-mri` skill | | |
| One-file standalone entrypoint | `python .agents/skills/mri-research-workflow/scripts/inline_helpers.py <module.py> <functions> --into <entrypoint.py>` copies the tested helpers; call it once per module with every name you need from it | | |

Import with `sys.path.insert(0, '.agents/skills/mri-reconstruction/scripts')`. `python <module>.py --api` prints the
conventions and a line per helper, `--api NAME` the whole contract (do not read the sources);
`scripts/test_rawrecon.py`, `scripts/test_reconlib.py`: worked examples. Never retype a helper: copy it
with `inline_helpers.py`. Helpers raise `ValueError` on a wrong layout or unit and warn
(`warnings.warn`) when the data do not settle a result: read them.

## Checks that prevent silent errors

1. **Write the conventions down first**: axis order and which sample is k = 0, encoding sign
   (exp(-i2πk·r): `ifft2c`; exp(+i2πk·r): `image_from_kspace(ksp, encoding_sign=+1)`), readout oversampling,
   output grid [y, x], units and time origin of every input.
2. **Validate with an independent forward model**: simulate a known asymmetric object or parameter set
   through your exact sampling and timing (`direct_dft_signed`, `direct_dft`, quadrature, analytic signals)
   at the noise level, feature width against the sampling step and region size of your data, measured
   with the final pipeline (state them); take the expected value from the definition, sharing no code or
   convention with the pipeline. Run it and call
   `recon_check(image, truth, reference=<zero-filled image of the same data>)`: identity, shift (0, 0),
   `nrmse` (no scale fit) not above `nrmse_reference` (equal: WARN); `min_corr=`, `scale_tol=` add
   verdicts. Parameters must come back. Compare on the regions you report. If the simulation contradicts
   a method that agreed with your data, test the change on the data first.
3. **Noise**: Psi = E[n n^H] from noise [coil, samples] (`noise_covariance`), times noise dwell / imaging
   dwell (`scale_noise_covariance`; pass the `noise_bandwidth` ratio unless the receiver filter is flat over
   the band), / N for N averages. SNR units: `snr_units_image` (fully sampled data; after GRAPPA or SENSE
   the noise SD, g sqrt(R) larger, varies: divide by `pseudo_replica(..., per_component=True)`); confirm a
   real-part SD of 1 on pure noise or pseudo-replicas, not from low-magnitude pixels.
4. **Choose the reconstruction by simulated error** (`rank_reconstructions` with your sampling and measured
   noise; `metric=` the endpoint error for a map deliverable): exact data consistency keeps or amplifies
   noise at R >= 3. Without `lamda` and iteration count, `sense_cg` and `nufft_least_squares` stop at the
   lowest estimated error: state the printed iterate. Regularize only when the endpoint error on simulated
   data improves (phantom structures of the size of your regions); report the bias of delivered region
   means (`regions=`).
5. **Maps are fitted in `quantitative-mri`** (add `.agents/skills/quantitative-mri/scripts` to the path; its
   fit gives the endpoint error for check 4). Hand over images combined with ONE set of phase-preserving
   weights for all echoes or volumes (`sense_combine`, [coil, echo, y, x]) and `noise_sigma`: the SD
   of ONE real noise component of the combined image (1 after `snr_units_image`, else
   `pseudo_replica(..., per_component=True)`), not per coil. Bipolar multi-echo data: first undo the
   readout reversal in k-space and call `remove_readout_oversampling`
   ([water-fat](../quantitative-mri/references/card-water-fat.md)).
6. **Standalone entrypoints** read every protocol value (matrix, coils, acceleration, delays, echo times,
   field strength, timing, scale factors) from the inputs; run them on a second simulated input with OTHER values.

## Before you finish

    python .agents/skills/mri-research-workflow/scripts/finish_check.py --require <every deliverable name> --brief <every request file> --json <file.json>:<entries the request names> \
        --rerun "python <entrypoint> <documented arguments with {inputs} and {out}>" --inputs <input folder> \
        --check "python .agents/skills/mri-reconstruction/scripts/mrfoundry_rawrecon.py --recon-check <simulated recon> <its truth> --reference <its zero-filled image>"

The check reads three `.npy` images [y, x] of your simulated case (check 2). Deliver in the folder the
task names (else the workspace root). Report numbers read from the saved outputs.

## Setup and scope

- Use the workspace interpreter (`.venv/bin/python` if present) and `-m pip install` only missing packages;
  numpy and scipy cover every helper except `nufft_least_squares` (SigPy). [Tool setup](../mri-research/references/tool-setup.md)
  only if an install fails or you need BART, Julia or a GPU toolbox.
- Ongoing projects with `.mrfoundry/INDEX.md`: [project memory](../mri-research/references/project-memory.md).
  Citations: [reading list](references/reading-list.md); evidence and claims:
  [evaluation guide](../mri-research-workflow/references/evaluation-and-attribution.md).
  Theory: [recon methods](references/recon-methods.md); software: [tools](references/tools.md); trained networks:
  [reading list](references/reading-list-learned.md).
- Acquisition, sampling or trajectory design: `pulse-sequence-design`.
