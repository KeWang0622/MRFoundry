# Papers and textbooks — quantitative-mri (diffusion)

[Skill instructions](../SKILL.md)

A starter reading list, organized by the decision it supports. DOI links lead to
publisher records; full text may require library access. Only links explicitly
marked as public manuscripts promise that access route. Topic pointers below are
reading guidance, not invented chapter or page numbers.

## Diffusion encoding

Stejskal EO, Tanner JE. **Spin Diffusion Measurements: Spin Echoes in the Presence of a Time-Dependent Field Gradient.** Journal of Chemical Physics, 1965;42:288–292. [DOI](https://doi.org/10.1063/1.1695690).

**Use it for:** Pulsed-gradient diffusion sensitization and the assumptions behind diffusion attenuation.

## Tensor model

Basser PJ, Mattiello J, LeBihan D. **MR diffusion tensor spectroscopy and imaging.** Biophysical Journal, 1994;66:259–267. [DOI](https://doi.org/10.1016/S0006-3495%2894%2980775-1).

**Use it for:** The tensor formulation, directional diffusion and tissue orientation.

## Tensor scalars and estimators

Basser PJ, Pierpaoli C. **Microstructural and physiological features of tissues elucidated by quantitative-diffusion-tensor MRI.** Journal of Magnetic Resonance, Series B, 1996;111:209–219.

**Use it for:** The definitions of MD and FA that `tensor_scalars` returns (AD and RD are the largest eigenvalue and the mean of the other two).

Salvador R, Peña A, Menon DK, Carpenter TA, Pickard JD, Bullmore ET. **Formal characterization and extension of the linearized diffusion tensor model.** Human Brain Mapping, 2005;24:144–155.

Veraart J, Sijbers J, Sunaert S, Leemans A, Jeurissen B. **Weighted linear least squares estimation of diffusion MRI parameters: strengths, limitations, and pitfalls.** NeuroImage, 2013;81:335–346.

**Use them for:** The weighted log-linear tensor fit and why its weights come from the fitted signal (`fit_tensor_lls(..., weighted=True)`).

## Noise floor of magnitude images

Gudbjartsson H, Patz S. **The Rician distribution of noisy MRI data.** Magnetic Resonance in Medicine, 1995;34:910–914.

Constantinides CD, Atalar E, McVeigh ER. **Signal-to-noise measurements in magnitude images from NMR phased arrays.** Magnetic Resonance in Medicine, 1997;38:852–857.

Miller AJ, Joseph PM. **The use of power images to perform quantitative analysis on low SNR MR images.** Magnetic Resonance Imaging, 1993;11:1051–1056.

**Use them for:** The floor of one-channel and root-sum-of-squares magnitudes (`background_sigma`, `n_channels`) and the power fit, M² = S0² exp(-2 b D) + 2 n_channels sigma², behind `adc_fit` with `noise_sigma`.

## Preprocessing

Andersson JLR, Sotiropoulos SN. **An integrated approach to correction for off-resonance effects and subject movement in diffusion MR imaging.** NeuroImage, 2016;125:1063–1078. [DOI](https://doi.org/10.1016/j.neuroimage.2015.10.019).

**Use it for:** Why susceptibility, eddy-current effects and motion must be handled before interpreting fitted maps.

## Practical references and software

[DWI/DTI practical guide](dwi-dti.md) · [DIPY tensor tutorial](https://docs.dipy.org/stable/examples_built/reconstruction/reconst_dti.html) · [FSL eddy documentation](https://fsl.fmrib.ox.ac.uk/fsl/docs/diffusion/eddy/index.html)

Software documentation explains installation and APIs; it does not replace the
method paper. The curated reading list is not a source for every statement in the
skill: cite the specific primary method, current documentation or standard used
when answering a research question. If a needed claim is unsupported, find its
source or label the uncertainty.
