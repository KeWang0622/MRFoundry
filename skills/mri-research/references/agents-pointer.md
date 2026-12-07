# Optional project pointer to MRFoundry skills

Some coding agents read a project instruction file (`AGENTS.md`, `CLAUDE.md`) before they consult installed
skills. Adding this short pointer makes MRI work start from the matching skill and end with the finish check.
It is optional and contains no data, results or task-specific content.

```markdown
## MRI work in this project

MRFoundry MRI skills are installed in `.agents/skills/` (or your agent's skills folder). Before writing code
for an MRI task, read the `SKILL.md` of the stage where your data start (raw k-space to a parameter map starts
in `mri-reconstruction`), find the row of its route table that matches the task, and read the one card that
row names (`references/card-<name>.md`). Import the tested helpers instead of re-deriving their maths; a helper
prints its contract with `python <module>.py --api <function>`. Open other files only when a table points to them.

- acquisition, pulse sequences, RF/gradient waveforms, Bloch simulation: `pulse-sequence-design`
- images from k-space (reconstruction, coil combination, trained reconstruction networks): `mri-reconstruction`
- parameter maps and concentrations from images or spectra (relaxometry, ASL, DCE, QSM, water-fat,
  diffusion-weighted data, spectroscopy): `quantitative-mri`
- hardware, field maps, shimming, coils, SAR, PNS, noise and SNR: `mri-hardware`
- studies with subjects or groups, statistics, reports and papers: `mri-research-workflow`
- fMRI/GLM, registration, segmentation, DICOM/NIfTI, formats, datasets, anything else: `mri-research`

Before finishing, run `python .agents/skills/mri-research-workflow/scripts/finish_check.py` with every
deliverable name, `--brief` with every file of the request, `--json <file.json>:<entries the request names>`
for every JSON deliverable and the documented entrypoint command. Fix every FAIL line; if the last line says
INCOMPLETE, add what it names or report that part as not checked.
```
