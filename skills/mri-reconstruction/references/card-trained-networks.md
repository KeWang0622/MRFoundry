# Card: trained networks (training, fine-tuning, applying, evaluating)

**Unrolled networks** combine iterative solver steps with learned regularizers or updates and measurement
consistency. Evaluate the forward model and data consistency, but do not treat consistency as proof of feature
fidelity: undersampling leaves information unconstrained, and priors can influence that information even when
measurement residuals are small.

Method families (VN, MoDL, E2E-VarNet, SSDU, score-based), frameworks (DIRECT, fastMRI, ATOMMIC, torchkbnufft)
and datasets with citations and licences: [methods, frameworks and data](learned-methods-and-frameworks.md).

- **Endpoints first.** Select endpoints for the intended use before training or tuning. Report standard image
  metrics with their conventions when useful, alongside task-relevant evidence. Distinguish perceived image
  quality from measured diagnostic performance; adding SSIM, VIF/LPIPS or appearance ratings does not establish
  the latter.
- **Split before anything is fitted.** Split by subject (or by volume when only one subject exists), tune on
  validation only, and touch the test set once at the end. Slices of the same volume in both training and test
  sets is leakage.
- **Same pipeline for every method and split.** Use one k-space normalization, one mask generator with recorded
  seeds, the same coil handling and the same test masks for the network and every baseline; normalize with
  statistics available at test time (for example from the undersampled data), not from the fully sampled target.
- **Fair classical baseline.** Compare against a tuned classical reconstruction (CG-SENSE or ESPIRiT with
  L1-wavelet, regularization tuned on validation) on the identical data and masks; build it with
  `scripts/mrfoundry_rawrecon.py` of this skill: `coil_maps_from_acs`, `sense_cg` with the `lamda` and `n_iter`
  that `rank_reconstructions` picks on validation data (state both: a call without them chooses an iteration
  count per data set, which is not a tuned baseline).
- **Metrics with conventions.** Compute NRMSE/PSNR/SSIM on magnitude images with the same scaling and within a
  stated region; state the data range used for PSNR/SSIM and report per-subject values with spread. On CPU,
  prefer small unrolled models with few cascades, and check data consistency of the output.
- **Quantitative endpoints** (R2*, T2, field, PDFF, ROI means): tune lambda, checkpoints and the method choice
  by the endpoint error on validation subjects (`rank_reconstructions(..., metric=...)` with your endpoint
  error), not by image NRMSE; use the structure shared across echoes or contrasts (all echoes as channels,
  joint or low-rank reconstruction); compute reported values from the exact saved reconstructions. A classical
  candidate whose tuning picks zero regularization is zero filling: widen the grid or use a stronger prior
  (TV, wavelets).
- **Watch for hallucination.** Generative and high-acceleration reconstruction can synthesize plausible but
  false structure. Test stability and behaviour on out-of-distribution data; prefer architectures anchored in
  data consistency.
- **Name the shipping baseline.** Vendor DL reconstruction (Siemens *Deep Resolve*, GE *AIR Recon DL*, Philips
  *SmartSpeed*) is the de-facto clinical comparator; reviewers will ask, so address it in related work even
  though the implementations are proprietary.
