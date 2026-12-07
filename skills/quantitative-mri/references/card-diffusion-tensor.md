# Card: diffusion tensor, gradient frames, FA and MD

Helpers: `scripts/gradient_frames.py`: `read_fsl_bvecs`, `array_from_fsl`, `fsl_from_world`, `world_from_array`,
`world_from_lps`, `bvals_bvecs_from_vectors`, `fit_tensor_lls`, `tensor_scalars`, `simulate_tensor_signal`
(`--api <function>` prints each contract). ADC and `sigma`: [ADC and fractions card](card-diffusion-fractions.md).

Calls: signals `(..., n)` with the volume axis LAST, b in s/mm², `g` as `(n, 3)` unit vectors, D in mm²/s.

    g = array_from_fsl(read_fsl_bvecs('dwi.bvec'), affine)  # FSL bvecs -> array-axis components
    D, evals, v1 = fit_tensor_lls(signals, bvals, g, b0_threshold=50.0, weighted=False)
    fa, md, ad, rd = tensor_scalars(evals, units='mm2/s')   # (3, 2, 1) -> FA 0.4629, MD 2, AD 3, RD 1.5
    v1_world = world_from_array(v1, affine)                 # orientation in world (RAS+) coordinates

`fit_tensor_lls` raises `ValueError` with the cause when the fitted directions do not determine the tensor (rank
below 6) or no b exceeds `b0_threshold`; without a volume at b ≤ `b0_threshold` it fits S0 and needs two shells. It
warns when a weighted vector is not unit (b encoded in the norm: `bvals_bvecs_from_vectors` first) and returns NaN,
with a count, for voxels with a non-positive sample. `weighted=True` when a shell lies well below the highest b
(b 200 next to b 1000, SNR 30: SD of MD 13 % by default, 2.6 % weighted).

## Checks

1. **Frames as a rule, then an independent test.** FSL bvecs are array-axis components with x negated when
   det(affine[:3, :3]) > 0; MRtrix3 `-grad` tables are world coordinates; vendor vector files state their own
   frame (for example patient LPS) and b-value encoding (b may scale with the squared vector norm). Fit in one
   declared frame and report orientations in world coordinates. Verify with `simulate_tensor_signal`: build
   signals from a known world fibre direction, pass them through YOUR conversion and fit, and confirm the
   reported direction. A check that reuses your conversion in both directions cannot detect a frame error.
2. **Shells for ADC/DTI come from the study or task, not from a habit.** A stated Gaussian (single-tensor)
   model: fit every diffusion-weighted volume. For in vivo data with shells above about 1500 s/mm², a
   conventional ADC/DTI may keep the lower shells (`adc_fit(..., bmax=1000)`); DKI fits all shells. Never
   hard-code a b cutoff in an entrypoint that is rerun on other schemes: it can leave fewer than six directions
   (`fit_tensor_lls` then raises).
3. **Units**: MD and ADC in mm²/s (brain tissue about 0.6e-3 to 1.0e-3, free water about 3e-3 at body
   temperature) or µm²/ms (x1000, `tensor_scalars(eigenvalues, units='um2/ms')`); b in s/mm². Check map medians
   with `finish_check.py --range` in the units the task asks for.
4. **Noise floor** at high b, sigma from background (`background_sigma`). One channel or a phase-preserving
   combination (`n_channels=1`): no correction while the weighted signals stay above about 3 sigma (MD within
   0.1 % with the lowest signal at 2.3 sigma, -1 % at 1.2 sigma). Root-sum-of-squares of 8 channels, b 1000,
   lowest signal 4.8 sigma: MD -9 %, FA -0.04. There average the repeats of each volume as power and correct
   them with the `sigma` of ONE repeat (not divided by √N),
   `floor_correct(np.sqrt(np.mean(M ** 2, axis=0)), sigma, n_channels=8, averaged=True)` (4 repeats: MD +0.5 %,
   FA +0.003), or combine the coils with `sense_combine`.
5. **Never `floor_correct` single voxels before the log fit**: MD rises (one channel, b 1000: +1.9 % with the
   lowest signal at 5 sigma, +10 % at 2 sigma; uncorrected +0.1 %, 0.0 %) and only voxels with a sample at 0
   return NaN (0.013 %, 77 %).
6. **Studies**: summarize per subject and session, declare the statistical unit of each endpoint, make every
   choice on development subjects only, recompute every reported number from the saved maps.
