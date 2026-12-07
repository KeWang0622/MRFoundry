# Quantitative maps

**Summary.** Use the tested helpers in `scripts/qmri_fit.py`, `scripts/fatwater_lib.py` and `scripts/qsm_lib.py` (numpy/scipy). State the
signal model and its time origin, check units, validate on data simulated by an independent route (closed form,
quadrature, Bloch or EPG simulation of your exact timing), and calibrate any fixed nuisance setting on
development data ([model calibration](model-calibration.md)). Call forms and checks per quantity are on the cards:
[relaxometry](card-relaxometry.md), [ASL](card-asl.md), [DCE](card-dce.md), [water-fat](card-water-fat.md),
[QSM](card-qsm.md).

## Relaxometry and dictionaries

In `qmri_fit.py` the contrast axis is the LAST axis and a fit returns times in the unit of its time argument.
`fit_monoexp` (T2, T2*; R2* = 1 / T2*; at low SNR pass `noise_sigma`, `n_channels` and `floor='power'`; tissue with
fat: R2* from `fit_fat_water`), `fit_inversion_recovery` (three parameters; complex images are phased voxel by
voxel, magnitude images by polarity restoration), `fit_vfa` (pass `b1`), `fit_dictionary` (match simulated curves;
pass `noise_sigma`, and `n_channels` for root-sum-of-squares images, for low-SNR magnitude data so the Rician floor
does not lengthen T2 or shorten T1; `interpolate=True` returns values between grid nodes), closed forms
`ernst_signal`, `ir_signal` (`tr=` for a fixed repetition time), `bssfp_signal` (its phase runs as
exp(-i 2 pi `off_resonance_hz` t), the opposite of a field map with phase = +2 pi f TE). Incomplete recovery or
readout perturbations: fit a simulation of the exact timing.

**Multi-echo spin echo with B1 inhomogeneity**: stimulated echoes bias mono-exponential T2. Use
`epg_t2_dictionary(n_echoes, esp, t2_grid, b1_grid, t1=...)` (B1 scales excitation and refocusing; `esp`, `t2_grid`
and `t1` in one time unit; pass the sample's own T1) with `fit_dictionary(..., noise_sigma=sigma)`; sigma from the
background (Rician). B1 above and below the value that
makes the refocusing angle 180° give identical trains: keep the B1 grid on one side unless a B1 map exists.
Cover the full B1 range expected (low B1 needs a grid reaching well below 0.5).

## Water-fat

Water-fat separation fits complex multi-echo gradient-echo images with water, multi-peak fat, a common R2* and a
field map (`fit_fat_water` in `fatwater_lib.py`) and gives the proton-density fat fraction (PDFF, `fat_fraction`) and
R2*. Main trap: pure fat at field f fits almost as well as pure water at f plus the main fat offset, so voxelwise
minima swap water and fat in isolated high-fat regions; `fit_fat_water` chooses among field-map candidates with a
smooth field. With uniform echo spacing `field_hz` is defined modulo 1/dTE. Call forms and conventions:
[water-fat card](card-water-fat.md).

## ASL

- Group control and label volumes by their own delay (BIDS aslcontext, per-volume PLD) with
  `asl_pairs_by_delay`; volume order and pairing vary between datasets.
- 2-D multi-slice: the effective delay of slice z is PLD + the excitation time of slice z after the first slice
  (`slice_delays(pld_first_s, acquisition_order, spacing_s)` for an acquisition order); pass per-voxel delays.
- Background suppression: `asl_effective_efficiency(alpha, n_pulses, eta_pulse)` (alpha x eta^n, consensus
  convention); M0 has no background suppression.
- M0 acquired with a finite TR: `m0_finite_tr(m0_measured, tr, t1_tissue)`. Pass the tissue M0; the helpers apply λ
  themselves, do not divide M0 by λ.
- Times in seconds (milliseconds raise an error in the CBF models); ΔM = control - label (a reversed subtraction
  warns).
- Single delay: `asl_cbf_pcasl` / `asl_cbf_pasl` (consensus formula, Alsop et al. 2015).
- Multiple delays: `fit_asl_multidelay(delta_m, m0, pld, tau)` with `asl_gkm_pcasl` (Buxton general kinetic
  model). Time since the START of labelling is τ + PLD; ATT is measured from the start of labelling. Using PLD
  alone shifts ATT by τ and scales CBF by exp(-τ/T1b). For PLD >= ATT the model equals the single-delay
  formula: use that equality as a check. ATT shorter than the shortest effective delay is not identifiable
  (reported as an upper bound). An arrival is tried only where two or more delays see signal (a voxel with
  signal at one delay only returns NaN); a best arrival later than the voxel's longest delay is returned with a
  warning, because CBF there rests on the rising part of the curve.
- Validate against a forward model that does not share the fitting code path (numerical integration of the
  kinetic model for your delays, label duration and slice timing).

## DCE

- `spgr_concentration(signal, t10, tr, flip_deg, relaxivity, n_baseline)` (`t10`, `tr` in seconds): M0 per voxel
  from the baseline frames and T10, exact SPGR inversion to R1, C = (R1 - R10) / relaxivity.
- Plasma AIF: Cp = Cblood / (1 - Hct), mean over the arterial mask (`fit_tofts(..., hematocrit=...)` divides a
  blood curve for you).
- `fit_tofts(t, ct, cp)`: exact convolution for Cp linear between (possibly non-uniform) frames
  (`conv_exp_pwlinear`), grid search in kep with closed-form Ktrans and vp, no initial guess. Rates are per
  unit of t (x60 for 1/min when t is in s; `time_unit='s'` adds `ktrans_per_min` and `kep_per_min`). An AIF known
  on a finer grid than the frames: `t_aif`; a bolus delay between artery and tissue: `delay_grid`. A rectangular
  `np.convolve` sum lags by half a frame and biases vp and Ktrans; `fit_tofts_linear` (Murase) is only an initial
  estimate.
- Validate the forward model against fine-grid quadrature, never against itself.

## QSM

Quantitative susceptibility mapping turns multi-echo gradient-echo phase into a field map, removes the background
field and inverts the dipole kernel to susceptibility in ppm relative to a reference region (`run_pipeline` in
`qsm_lib.py`). Main trap: the default-geometry self-test hid a field-map failure seen only with other echo spacing
and grids, so `python qsm_lib.py --selftest` with the data's own acquisition must PASS first; B0 is given in the
ARRAY axis frame (an oblique slab is not (0, 0, 1)). Call forms and conventions: [QSM card](card-qsm.md).
