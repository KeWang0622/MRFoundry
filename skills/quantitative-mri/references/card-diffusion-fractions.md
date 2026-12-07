# Card: ADC, noise floor, signal fractions, diffusivity spectra

Helpers: `scripts/spectrum_fit.py`: `background_sigma`, `floor_correct`, `adc_fit`, `fit_weights`, `fit_fixed_basis`,
`calibrate_basis`, `fraction_below`, `stratified_recovery_test` (`--api <function>` prints each contract).
Fixed settings: [model calibration](model-calibration.md). Tensor and frames: [tensor card](card-diffusion-tensor.md).

Calls: signals `(..., n_b)` with the b axis LAST (fraction fits: `(n_voxels, n_b)`); b in s/mm² with D in mm²/s.
`sigma` is the SD of one real noise component of ONE voxel, also for an averaged curve (root of the mean power;
`sigma` is not divided by √N); `n_channels` is 1 for one channel or a phase-preserving combination and the number of
channels for root-sum-of-squares.

    sigma = background_sigma(magnitude, background_mask, n_channels=1)
    adc = adc_fit(signals, bvals, bmax=None, bmin=0.0)               # one channel, highest b above 3 sigma
    adc = adc_fit(signals, bvals, noise_sigma=sigma, n_channels=8)   # root-sum-of-squares of 8 channels
    curve = floor_correct(np.sqrt(np.mean(roi ** 2, axis=0)), sigma, n_channels=1, averaged=True)   # region, then adc_fit
    w = fit_fixed_basis(signals, bvals, diffusivities, sigma=sigma, n_channels=1)   # fractions, rows sum to 1
    f = fraction_below(w, diffusivities, cutoff)

`fit_weights` and `fit_fixed_basis` raise `ValueError` when b and the basis are not in reciprocal units.

## Checks

1. **Shells for ADC come from the study or task, not from a habit.** A stated Gaussian (single-tensor) model:
   fit every diffusion-weighted volume. In vivo shells above about 1500 s/mm²: a conventional ADC may keep the
   lower shells (`adc_fit(..., bmax=1000)`). Never hard-code a b cutoff in an entrypoint that is rerun on other
   schemes: it can leave no volumes (`adc_fit` raises below two distinct b-values).
2. **Units**: MD and ADC in mm²/s (brain tissue about 0.6e-3 to 1.0e-3, free water about 3e-3 at body
   temperature) or µm²/ms (x1000); b in s/mm². Check map medians with `finish_check.py --range` in the units
   the task asks for.
3. **Noise floor** at high b: sigma from background (`background_sigma`), then correct averaged power
   (`floor_correct`, `averaged=True`) or fit with `noise_sigma` (check 4). Never fit the log of floor-corrected
   single voxels: the mean ADC rises (+3.9 % at 5 sigma at the highest b, +7.5 % at 2 sigma; uncorrected 0.0 %,
   -2.2 %) and only voxels with a sample at 0 return NaN (0.008 %, 26 %).
4. **Which ADC call.** One channel, signal at the highest b of 3 sigma or more: `noise_sigma=None` (mean bias
   within 0.2 %; -2 % at 2.2 sigma, -11 % at 1.5 sigma). Root-sum-of-squares: always `noise_sigma` and
   `n_channels` (8 channels, b up to 2000, S0 = 20 sigma: -19 % without, +0.8 % with). Lower SNR, or only two
   b-values: the voxelwise mean of the noise-aware fit rises (8 channels, S0 = 8 sigma: +7 %, median +2 %), so
   average the power over the region first (third call above: within 1 %) or report the median.
5. **Fractions and spectra are ill-conditioned**: default to a regularized spectrum with the weight chosen on
   development data; calibrate any fixed basis on pooled development curves (`calibrate_basis`) and check
   identifiability; never copy diffusivities from examples, other organs or protocols.
6. **Stratified recovery tests** (`stratified_recovery_test`): truth for each compared group from development
   fits, a generative model that differs from the fitting basis, the real b-values and noise. Choose settings
   by the worst group or bin RMSE, then confirm the worst bias and voxelwise stability (`retest_tol=`: the
   fraction of voxels whose estimate changes between two noise realizations).
7. **Studies**: summarize per subject and session, declare the statistical unit of each endpoint, make every
   choice on development subjects only, recompute every reported number from the saved maps.
