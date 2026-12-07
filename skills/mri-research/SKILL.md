---
name: mri-research
description: >-
  Start here when an MRI task matches no other skill or you are unsure where
  it belongs: routes to the skills for sequence design, reconstruction,
  quantitative MRI, study workflow and hardware, and holds the shared base
  (tool setup, DICOM/NIfTI/BIDS formats, project memory). For image analysis
  (DICOM geometry and orientation, registration, segmentation, FreeSurfer,
  fMRI/GLM) it ships no tested helper: it names the standard tool and the
  calls that settle the conventions. Also foundations, datasets and reading.
metadata:
  author: Ke Wang
  version: "0.14.0"
---

# MRFoundry: MRI Research Index

Find the row that matches the task and open that skill or file. A task that passes through several stages (raw
k-space to a parameter map) starts with the `SKILL.md` of the stage where its data start and the one card
(`references/card-<name>.md`) that the matching route row of that skill names. A helper prints its contract with
`python <module>.py --api <function>`.

## Route

| Task | Go to |
|---|---|
| Pulse sequences, RF and gradient waveforms, Pulseq export, Bloch simulation | `pulse-sequence-design` skill |
| k-space to images (coil combination, images in SNR units); trained reconstruction networks | `mri-reconstruction` skill |
| Images or spectra to physical quantities: diffusion (ADC, DTI/DKI, fractions, tractography), perfusion (ASL, DCE), T1/T2/T2*, EPG, water-fat (PDFF), QSM, **MR spectroscopy quantification** | `quantitative-mri` skill (QSM: `quantitative-mri/scripts/qsm_lib.py`; spectroscopy: `quantitative-mri/scripts/mrs_lib.py`) |
| Studies, statistics, sample size, write-ups, manuscript reviews, proposals, deliverable checks | `mri-research-workflow` skill (run its writing check and finish check) |
| Hardware, shimming, field maps, SAR, PNS, receiver noise | `mri-hardware` skill |
| DICOM/NIfTI geometry and orientation, registration, segmentation, FreeSurfer, fMRI/GLM, fMRIPrep | No tested helper and no end check ship for these: use the table "Image analysis" below; tool overview in [analysis and processing](references/analysis-processing.md) |
| File formats (DICOM, NIfTI, BIDS, ISMRMRD, twix, P-file) and datasets | [data and formats](references/data-and-formats.md) |
| Fixed settings of a model-based estimate | [model calibration](../quantitative-mri/references/model-calibration.md) |
| Installing or repairing tools (pip and conda names; read on when an install fails) | [tool setup](references/tool-setup.md) |
| Method comparisons, evidence and citation audits | [evaluation and attribution](../mri-research-workflow/references/evaluation-and-attribution.md) |
| Physics and courses; sequences overview; reconstruction methods; software; hardware overview | [foundations](references/foundations.md), [sequences and trajectories](../pulse-sequence-design/references/sequences-and-trajectories.md), [recon methods](../mri-reconstruction/references/recon-methods.md), [tools](../mri-reconstruction/references/tools.md), [hardware](../mri-hardware/references/hardware.md) |
| Papers, APIs, venues and writing; image contrast primer | [literature access](../mri-research-workflow/references/literature-access.md), [publishing](../mri-research-workflow/references/publishing.md), [radiology primer](references/radiology-primer.md), [reading list](references/reading-list.md) |
| Project notes across sessions (only when `.mrfoundry/INDEX.md` exists or the user asks); optional `AGENTS.md` pointer | [project memory](references/project-memory.md), [agents pointer](references/agents-pointer.md) |

## Image analysis: standard tools, no shipped helper

MRFoundry has no tested helper for the four tasks below, so nothing here checks your result. Use the standard tool,
record its version, and put the listed calls into the script: they settle the conventions that most often go wrong.

| Task | Standard tool (install) | Calls that settle the convention |
|---|---|---|
| DICOM to NIfTI, geometry, orientation | `dcm2niix` (conda-forge `dcm2niix`); by hand `pydicom` and `nibabel` (pip), snippet in [data and formats](references/data-and-formats.md) | Axis codes: `nib.aff2axcodes(img.affine)`; reorient with `nib.as_closest_canonical(img)`, not by transposing the array. Slice order: `n = np.cross(iop[:3], iop[3:])`, sort by `np.dot(n, ds.ImagePositionPatient)` (not by file name or `InstanceNumber`); slice step from those positions, not from `SliceThickness`. In-plane: `PixelSpacing[0]` (row spacing) goes with the column cosines `iop[3:]`, `PixelSpacing[1]` with `iop[:3]`. DICOM is LPS+, NIfTI RAS+: negate x and y |
| Registration, resampling | SimpleITK (pip `SimpleITK`), ANTsPy (pip `antspyx`), DIPY (pip `dipy`); FSL or ANTs binaries | A resampler takes the map from the OUTPUT grid to the input image: `sitk.Resample(moving, fixed, transform, interpolator)` with the transform that `ImageRegistrationMethod.Execute(fixed, moving)` returns; `scipy.ndimage.affine_transform(input, matrix, offset)` wants output-to-input too. Report one landmark or overlap number after against before |
| Segmentation, label images, overlap | TotalSegmentator (pip `TotalSegmentator`), nnU-Net (pip `nnunetv2`), FreeSurfer | Resample labels with nearest neighbour: `sitk.sitkNearestNeighbor`, `order=0` (scipy, nibabel), `interpolation="nearest"` (nilearn). Dice on ONE grid: assert `a.shape == b.shape and np.allclose(affine_a, affine_b)`, then `2 * (a & b).sum() / (a.sum() + b.sum())`. Volume in ml: `mask.sum() * abs(np.linalg.det(affine[:3, :3])) / 1000` |
| fMRI first-level GLM | nilearn (pip `nilearn`) after fMRIPrep (container); SPM, FSL FEAT, AFNI | Timing: `FirstLevelModel(t_r=TR, slice_time_ref=0.5)` if slice timing was referenced to the middle of the TR (fMRIPrep default), with onsets in seconds from the first KEPT volume: `events["onset"] -= n_dropped * TR`. Noise: `noise_model="ar1"`, not `"ols"`. Group level: one map per subject into `SecondLevelModel().fit(maps, design_matrix=design)` |

## Ground rules

Confirm load-bearing links resolve; respect dataset licences and access gates; summarize rather than copy
copyrighted text; image reading here is orientation, not diagnosis; cite primary sources.

## Before you finish

    python .agents/skills/mri-research-workflow/scripts/finish_check.py --require <every deliverable name> --brief <every request file> --json <file.json>:<entries the request names> \
        --rerun "python <entrypoint> <documented arguments with {inputs} and {out}>" --inputs <input folder> \
        --check "python <your check on a case with a known answer: one PASS or FAIL line per comparison>"
