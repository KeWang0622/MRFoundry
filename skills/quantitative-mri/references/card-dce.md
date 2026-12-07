# Card: DCE (signal to concentration, extended Tofts)

Helpers: `scripts/qmri_fit.py`: `spgr_concentration`, `fit_tofts`, `tofts_concentration`, `conv_exp_pwlinear`,
`fit_tofts_linear` (`--api <function>` prints each contract; worked examples: `scripts/test_qmri_fit.py`).
Import folder: `.agents/skills/quantitative-mri/scripts`.

Conventions: time axis LAST, `[..., n_t]`; `t10` and `tr` in SECONDS (milliseconds give a warning),
`flip_deg` in degrees, `relaxivity` in 1/(mM s), concentrations in mM; `t` = frame times on one clock in any
unit, may be non-uniform, and `t[0]` is the start of the integral (start the series before the bolus); `cp` is
the PLASMA concentration; `ktrans` and `kep` come back per unit of `t`; `ve`, `vp` are fractions.

    C, m0 = spgr_concentration(signal, t10, tr, flip_deg, relaxivity, n_baseline, b1=b1_map)    # tissue [..., n_t]
    Cb, _ = spgr_concentration(artery_signal, t10_blood, tr, flip_deg, relaxivity, n_baseline)  # mean arterial curve [n_t]
    res = fit_tofts(t, C, Cb, time_unit='s', hematocrit=hct)                                    # hct as a fraction
    ktrans_per_min, ve, vp, rmse = res['ktrans_per_min'], res['ve'], res['vp'], res['rmse']

## Checks

1. **Concentration.** `spgr_concentration` takes M0 per voxel from the mean of the first `n_baseline` frames
   (frames before the bolus: count them on the arterial curve) and `t10`, inverts every frame exactly to R1 and
   returns C = (R1 - R10) / relaxivity. `t10` is a measured map (`fit_vfa`) or the value stated with the data;
   blood has its own `t10`. `b1` = actual / nominal flip angle, the same map as for the T10 fit. It warns when
   `tr` is 1 or more, the median `t10` is above 20, or `tr` exceeds `t10` (milliseconds or two units).
2. **Plasma AIF.** Cp = Cblood / (1 - Hct), mean over the arterial mask. Pass the blood curve with `hematocrit=`,
   or divide it yourself and leave `hematocrit` out; never both.
3. **Rate units.** `res['ktrans']` and `res['kep']` are per unit of `t`. With `time_unit='s'` (or `'min'`) the
   result also holds `ktrans_per_min` and `kep_per_min`, and a `t` spanning less than 20 with `'s'` or more than
   120 with `'min'` raises. Example: 0.00332 per s is 0.199 per min. Say the unit with every reported value.
4. **AIF sampling.** The convolution is exact for Cp linear between its samples (`conv_exp_pwlinear`); a
   rectangular `np.convolve` sum lags by half a frame and biases vp and Ktrans. Frames of 5 to 15 s undersample
   a first pass of about 10 s: when the AIF is known on a finer grid (a population curve, a separate fast
   series) pass it as `cp` with `t_aif` (its times, on the clock of `t` and covering `t`). Measured with 12 s
   frames and an 8 s first pass: Ktrans error 4.1 % with the AIF at the frames, 0.10 % with `t_aif`.
5. **Bolus delay.** The tissue curve starts later than the artery: pass `delay_grid=np.arange(0, 10.5, 0.5)`
   (unit of `t`; positive = tissue later) together with `t_aif`; `res['delay']` holds the delay chosen per
   voxel. A 5 s delay left out cost 31 % in Ktrans in the same test.
6. **Model.** `extended=False` fits vp = 0. `ve` above 1 (no washout within the scan) is returned as fitted:
   report it, do not clip it. The kep grid defaults to 1e-3 / duration up to 5 / median frame spacing
   (`kep_range`, `n_grid`): a kep at either end is a bound. `fit_tofts_linear` (Murase 2004) is an initial
   estimate only.
7. **Validate** the whole chain against fine-grid quadrature of the Tofts integral written on its own (AIF
   sampled every 0.01 s, trapezoid rule), never against `tofts_concentration`, which shares the code of the
   fit: simulate the tissue signal with the SPGR equation for known Ktrans, ve, vp at your frame times, add
   noise, run both steps, compare. Then `finish_check.py --range <map>:<low>:<high>` in the unit you deliver.
