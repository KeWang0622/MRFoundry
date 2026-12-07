# Calibrating model-based quantitative estimates

Use this for any estimate that depends on a fitted signal model with fixed settings:
signal-fraction and diffusivity-spectrum models (RSI, NNLS spectra, IVIM, free water),
multi-component T2 and myelin water, magnetization transfer, perfusion and DCE models,
and relaxometry with fixed nuisance parameters. These models often fit the data well
while the target parameter is biased, because neighbouring parameters trade off.

## Procedure

1. **Define the target and its tolerance**: the quantity reported (e.g. a fraction,
   rate or relaxation time per region) and the error that would change a
   conclusion.
2. **Separate development and held-out data.** Choose every model setting (fixed
   parameters, basis, regularization weight, thresholds) on development data only,
   never on the held-out data and never by the size of the effect you hope to show.
3. **Calibrate on pooled development curves.** Average voxels into region,
   tissue-class or subject curves for high SNR (magnitudes as POWER, step 7). Fit
   each candidate model or fixed setting, then compare residual RMS and residual
   pattern across the acquisition variable (b, TE, TI, time). Prefer the simplest
   model without a systematic residual. Without development data, use literature
   values for the same organ, field strength and protocol, and report a
   sensitivity range.
4. **Check identifiability.** Vary each fixed nuisance parameter across the range the
   data cannot reject (near-best residuals) and report how much the target moves for
   each compared group. If it moves more than the tolerance, the data do not determine
   the target under this model: add flexibility (regularized spectrum, more
   compartments) or report the dependence.
5. **Run stratified recovery tests.** Simulate the actual acquisition and noise level.
   Draw truth parameters for each compared group from development fits, and generate
   signals with a model that differs from the fitting model (continuous distributions,
   partial volume, noise floor). Report bias and spread (voxelwise precision) per group and
   per true-value bin, and the slope of estimate versus truth.
   A pooled bias near zero proves nothing about any one tissue. Choosing settings
   by pooled RMSE over a broad prior selects the prior's centre, and minimizing bias alone
   favours weak regularization with unstable voxel values.
6. **Choose hyperparameters with an outcome-blind criterion that is sensitive to the
   target**: worst-group or binned recovery RMSE (bias and spread) at
   development-calibrated parameters, or a discrepancy principle for regularization; then
   confirm the worst bias and the voxelwise precision or test-retest stability meet the
   study's requirements. Signal-prediction error alone is often insensitive to the target.
7. **Model the noise**: sigma from background (`background_sigma`; `n_channels` for
   root-sum-of-squares) or repeats is the SD of one real component of ONE voxel, not divided
   by √N (averaging does not lower the floor). A voxelwise log-linear fit of one-channel data
   needs no correction while the last sample is above about 3 sigma (ADC: mean bias within
   0.2 %; -2 % at 2.2 sigma, -11 % at 1.5 sigma). Below that, or on root-sum-of-squares data,
   correct averaged power,
   `floor_correct(np.sqrt(np.mean(M ** 2, axis=0)), sigma, n_channels, averaged=True)`, or put
   the floor into the model (`adc_fit` or `fit_monoexp(..., floor='power')` with `noise_sigma`
   and `n_channels`). Never take the log of floor-corrected single voxels: the mean ADC rises
   (+3.9 % at 5 sigma, uncorrected 0.0 %) and only voxels with a sample at 0 return NaN.
8. **Report** the chosen settings with the residual evidence, the identifiability
   spread, the stratified recovery bias and the limitations.

## Helpers

- `quantitative-mri/scripts/spectrum_fit.py`: `calibrate_basis`, `stratified_recovery_test`,
  `fit_weights` (regularized NNLS), `fit_fixed_basis`, `background_sigma`, `floor_correct`, `adc_fit`;
  calls and checks: [ADC and fractions card](card-diffusion-fractions.md).
- `quantitative-mri/scripts/qmri_fit.py`: closed-form and dictionary fits for
  relaxometry; use them inside the same procedure.
