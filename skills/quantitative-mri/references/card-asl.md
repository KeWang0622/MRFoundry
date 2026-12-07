# Card: ASL (CBF and arrival time)

Helpers: `scripts/qmri_fit.py`: `asl_pairs_by_delay`, `slice_delays`, `asl_effective_efficiency`, `m0_finite_tr`,
`asl_cbf_pcasl`, `asl_cbf_pasl`, `fit_asl_multidelay`, `asl_gkm_pcasl` (`--api <function>` prints each contract;
worked examples: `scripts/test_qmri_fit.py`). Import folder: `.agents/skills/quantitative-mri/scripts`.

Conventions: every time in SECONDS (above 20 s raises `ValueError`: divide ms by 1000); `delta_m` = control -
label (a negative median warns: swap the subtraction); volume or delay axis LAST; `pld` runs from the END of
labelling to the readout; `att` (arrival time) from the START of labelling, so the time since the start of
labelling is `tau + pld`; `m0` = fully relaxed signal of the TISSUE voxel in the scaling of `delta_m`: the helpers
apply `partition` (lambda, 0.9 ml/g) themselves, do not divide M0 by lambda; `efficiency` is a fraction (percent
raises); CBF in ml/100 g/min.

    delays, delta_m = asl_pairs_by_delay(volumes, volume_types, delays)     # 'control' / 'label' per volume
    pld_z = slice_delays(pld_first_s, acquisition_order, spacing_s)         # [n_slices], by slice index
    eff = asl_effective_efficiency(alpha, n_pulses, eta_pulse)              # labelling x background suppression
    m0 = m0_finite_tr(m0_measured, tr, t1_tissue)                           # M0 scan with a short TR
    cbf = asl_cbf_pcasl(delta_m, m0, pld, label_duration, t1_blood, efficiency=eff)             # one delay
    cbf, att = fit_asl_multidelay(delta_m, m0, pld, tau, t1_blood=t1_blood, efficiency=eff)    # two or more delays

## Checks

1. **Grouping.** Group control and label volumes by their own delay (BIDS aslcontext, per-volume PLD) with
   `asl_pairs_by_delay`; volume order and pairing vary between datasets. It raises when a delay lacks
   `'control'` or `'label'` volumes and lists the words found; other words (M0 scans) are ignored.
2. **Slice timing.** 2-D multi-slice: the delay of slice z is PLD + the time of its excitation after the first
   slice. `slice_delays` takes the slice indices in the order they were excited and returns the delay per slice
   index; broadcast it along the slice axis (`pld [..., n_delay]`).
3. **Efficiency.** `asl_effective_efficiency` = alpha x eta_pulse^n_pulses (consensus convention). Leaving out
   the background-suppression pulses underestimates CBF by eta^n. Defaults of `efficiency`: 0.85 (pCASL), 0.98
   (PASL). The M0 image has no background suppression.
4. **M0 and blood T1.** M0 scan with a TR below about 5 T1: `m0_finite_tr`; pass that tissue M0 unchanged.
   `t1_blood` defaults to 1.65 s (3 T; 1.35 s at 1.5 T).
5. **Single delay.** `asl_cbf_pcasl`, or `asl_cbf_pasl(delta_m, m0, ti, ti1)` for QUIPSS II (`ti1` = bolus
   duration): consensus formula (Alsop et al., MRM 2015), valid when the delay is at least the arrival time.
6. **Multiple delays.** `fit_asl_multidelay` fits the Buxton model `asl_gkm_pcasl`. Taking PLD alone as time
   shifts ATT by tau and scales CBF by exp(-tau / T1b). For `pld >= att` the model equals the single-delay
   formula: use that equality as a check. Read the result so:
   - (cbf, att) = NaN: the signal is at one delay only (two unknowns from one sample), or an input is not finite.
   - A best arrival later than the voxel's longest delay is returned, with a counted warning: CBF there rests on
     the rising part of the curve; mask with `att > np.max(pld)` if the study excludes such voxels.
   - `att` = NaN where `cbf` = 0. ATT shorter than the shortest delay is an upper bound; CBF stays exact.
   - CBF >= 0 biases the mean of noisy voxels upward: for a region value fit the region-mean curve.
7. **Validate** against a forward model that does not share the fitting code path: integrate the kinetic model
   numerically for your delays, label duration and slice timing (not with `asl_gkm_pcasl`), add noise, fit,
   compare. Then `finish_check.py --range <cbf map>:<low>:<high>`.
