# MRI image analysis & processing

[Skill instructions](../SKILL.md)

**Summary.** For images (not k-space): convert with dcm2niix, keep the affine and orientation, organize as
BIDS, then use established pipelines (fMRIPrep, FreeSurfer, ANTs/FSL registration, nilearn for GLMs). Report
the statistical unit and the exact pipeline versions. MRFoundry ships no tested helper and no end check for
these tasks: the calls that settle the usual convention errors (orientation, slice order, direction of a
transform, interpolation of labels, GLM timing) are in the table "Image analysis" of the
[skill index](../SKILL.md), and the pip and conda names in [tool setup](tool-setup.md).

Use this once you have **images** (not raw k-space): organizing, converting,
registering, segmenting, and analyzing MR data. This is the "after
reconstruction" half of MRI research — structural, functional, and diffusion
analysis, plus the neuroimaging pipelines the community standardizes on. For
getting from scanner raw data to images, see [`recon-methods.md`](../../mri-reconstruction/references/recon-methods.md) and
[`data-and-formats.md`](data-and-formats.md).

All tools below were link-verified; pick by task, and point users to each
project's own docs for depth (pointer-not-dump).

## File formats & dataset organization

DICOM, NIfTI and BIDS, their readers and converters, and the DICOM geometry rules are in one place:
[data and formats](data-and-formats.md), section "Image-level formats".

## The major neuroimaging suites (structural / multi-modal)

These are the field's workhorses; each spans many tasks (registration,
segmentation, stats). Choose by ecosystem and modality:

- **FreeSurfer** — https://surfer.nmr.mgh.harvard.edu/ — cortical surface
  reconstruction and subcortical segmentation from structural (T1) MRI; the
  standard for cortical thickness / surface analysis.
- **FSL** — https://fsl.fmrib.ox.ac.uk/fsl/docs/ — library
  covering fMRI (FEAT), diffusion (FDT), structural (FIRST/FAST), and
  registration (FLIRT/FNIRT); includes perfusion (BASIL) and MRS (FSL-MRS).
- **SPM** — https://www.fil.ion.ucl.ac.uk/spm/ — MATLAB toolbox for statistical
  parametric mapping of fMRI/PET (and M/EEG); the classic mass-univariate GLM
  ecosystem. **Ask which version:** development moved to
  https://github.com/spm/spm and numbering switched to calendar releases (latest
  stable **25.01.02**, Jan 2025; 26.01 in release candidate). A great deal of
  published work and many third-party toolboxes still assume **SPM12**, so paths
  and scripts are not interchangeable — name the version in a methods section.
- **AFNI** — https://afni.nimh.nih.gov/ — a broad C/Python suite focused on
  functional MRI processing, analysis, and visualization.
- **ANTs** (ANTsX) — https://github.com/ANTsX/ANTs — best-in-class registration
  (SyN), plus segmentation and template/normalization tools; usable standalone
  or from other pipelines. Python via ANTsPy (pip `antspyx`).
- **SimpleITK** — https://simpleitk.org/ — registration and resampling from
  Python with a pip wheel; **DIPY** (below) also registers volumes.

## Functional MRI (fMRI)

- **Preprocessing:** **fMRIPrep** (https://github.com/nipreps/fmriprep) — a
  BIDS-native preprocessing pipeline that has become the community default.
  Runs as a container on a BIDS dataset.
- **Analysis:** **nilearn** (https://github.com/nilearn/nilearn) for
  Python-based statistics/ML and connectivity on NIfTI data; or the GLM/stats
  in SPM, FSL (FEAT), and AFNI. Covers task and resting-state (functional
  connectivity) designs.

## Quality control & motion correction

- **MRIQC** — https://github.com/nipreps/mriqc — automated image-quality metrics
  and visual reports for structural and functional MRI; run it before analysis
  to catch bad scans.
- **Retrospective motion correction:** FSL **MCFLIRT**
  (https://fsl.fmrib.ox.ac.uk/fsl/docs/#/registration/mcflirt) and SPM
  **Realign** align a time series after acquisition; fMRIPrep does this within
  its pipeline. (Prospective/real-time motion correction is an acquisition
  topic — see [`sequences-and-trajectories.md`](../../pulse-sequence-design/references/sequences-and-trajectories.md).)

## Diffusion MRI (dMRI)

For DWI/DTI inputs, gradient conventions, fitting and QC, read the
[diffusion guide](../../quantitative-mri/references/dwi-dti.md) and use the
`quantitative-mri` skill.

- **MRtrix3** — https://github.com/MRtrix3/mrtrix3 — advanced diffusion modeling
  (constrained spherical deconvolution) and tractography (fibre density, ACT).
- **DIPY** — https://dipy.org/ — Python diffusion library: DTI/DKI fitting,
  registration, tractography, denoising.
- **FSL FDT** (within FSL, above) — DTI fitting, bedpostx/probtrackx
  probabilistic tractography.
- **TractSeg** — https://github.com/MIC-DKFZ/TractSeg — CNN-based automatic
  white-matter tract segmentation (skips manual ROI drawing).

## Segmentation (deep learning)

- **nnU-Net** — https://github.com/MIC-DKFZ/nnUNet — self-configuring
  segmentation framework; a strong baseline that adapts to a new dataset with
  minimal tuning. The default first thing to try for a new seg task.
- **TotalSegmentator** — https://github.com/wasserth/TotalSegmentator —
  pretrained segmentation of 100+ anatomical structures (CT and MR).
- **MONAI** — https://github.com/Project-MONAI/MONAI — PyTorch framework for
  medical-imaging deep learning (transforms, networks, losses, training);
  build custom pipelines when nnU-Net's fixed recipe isn't enough.

## Cardiac, body, MSK & radiomics

Analysis beyond the brain — where deep-learning segmentation and quantitative
feature extraction dominate:

- **Cardiac** — cine segmentation (LV/RV/myocardium), strain, and parametric
  mapping. **nnU-Net** (above) is the de-facto backbone; compare models on the ACDC
  and M&Ms cardiac datasets (see [`data-and-formats.md`](data-and-formats.md)), and use **MONAI** for
  custom models.
- **Body & MSK** — abdominal-organ and musculoskeletal segmentation:
  **TotalSegmentator** (100+ structures) and nnU-Net are the usual starting
  points.
- **Radiomics** — extract reproducible quantitative image features (shape,
  first-order intensity, texture) from images + masks for downstream modeling.
  **pyradiomics** — https://github.com/AIM-Harvard/pyradiomics — is the standard
  (van Griethuysen JJM, et al. *Cancer Res* 2017;77(21):e104–e107,
  doi:10.1158/0008-5472.CAN-17-0339). Follow **IBSI** conventions for feature
  standardization.

## Workflow & reproducibility

- **Nipype** — https://github.com/nipy/nipype — wraps FSL/SPM/FreeSurfer/ANTs/
  AFNI behind uniform Python interfaces and a workflow engine, so multi-tool
  pipelines are scriptable and reproducible.
- Prefer **BIDS + BIDS Apps + containers** (Docker/Singularity) for
  reproducible analyses; most modern pipelines (e.g., fMRIPrep) ship this way.

## Which tool for which task (quick guide)

- *Convert scanner DICOMs to analysis-ready NIfTI/BIDS* → dcm2niix (+ heudiconv
  for BIDS).
- *Cortical thickness / surface analysis from a T1* → FreeSurfer.
- *Register/normalize volumes to a template* → ANTs (SyN) or FSL FLIRT/FNIRT.
- *Preprocess a task/resting fMRI dataset* → fMRIPrep, then nilearn/FSL/SPM/AFNI
  for stats.
- *Tractography / white-matter analysis* → MRtrix3 or DIPY; TractSeg for
  automated tracts.
- *Segment an organ/structure/lesion* → try TotalSegmentator (if covered) or
  nnU-Net; MONAI to build a custom model.
- *Glue several tools into one reproducible pipeline* → Nipype + BIDS.
- *Check data quality before analysis* → MRIQC.
- *Segment cardiac cine / compare a model* → nnU-Net on ACDC or M&Ms.
- *Extract radiomic features for modeling* → pyradiomics (follow IBSI).
