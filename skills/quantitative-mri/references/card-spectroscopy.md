# Card: MR spectroscopy, raw transients to concentrations

`scripts/mrs_lib.py` (`--api NAME` prints a contract); worked example: `scripts/test_mrs_lib.py`.

FIDs: complex, time on the last axis; `dwell_s` in seconds, `f0_hz` in Hz, `carrier_ppm` = ppm at the receiver
frequency. A line at delta ppm evolves as exp(+2 pi i (delta - carrier_ppm) f0_hz 1e-6 t): on `ppm_axis` the metabolite
lines of `spectrum(fid)` lie between 0.2 and 4.2 ppm. If they lie mirrored about `carrier_ppm`, pass `np.conj` of every
FID. Receiver off water: `info['water_offset_hz']` is near (4.7 - carrier_ppm) f0_hz 1e-6, with that sign.

    import mrs_lib as m
    # 1 same physical units: divide by the stored scale factor (and by the number of transients if summed)
    met, wat = met_raw / met_scale, wat_raw / wat_scale       # [n_transients, n_coils, n_points]
    # 2 coil combination, alignment, average, eddy-current correction
    fid, water_fid, info = m.preprocess_svs(met, wat, dwell_s, remove_linear=False)
    # 3 fit; basis FIDs: 1 mmol/L, signal 1 per proton (supplied, or built from the resonances)
    basis, protons = m.basis_from_peaks(peaks, len(fid), dwell_s, f0_hz, carrier_ppm)
    fit = m.lcm_fit(fid, basis, dwell_s, f0_hz, carrier_ppm, ppm_range=(0.2, 4.2), restarts=2)
    # 4 water reference
    water_amp = m.water_amplitude(water_fid, dwell_s)
    att_m = m.relaxation_attenuation(tr, te, t1_met, t2_met)
    att_w = {c: m.relaxation_attenuation(tr_water, te_water, t1_water[c], t2_water[c]) for c in fractions}
    conc = {k: m.water_referenced_concentration(fit['amplitudes'][k], water_amp, att_m, fractions, water_contents_mM,
                att_w, basis_protons=fit['basis_protons'][k], metabolite_protons=protons[k], unit='molar') for k in protons}

- Step 2 in four calls: `combine_coils(fids, water_fids)` (one weight set from the water reference for both series; a
  plain coil mean cancels signal), `spectral_registration(fids, dwell_s)` per series (frequency and phase drift), mean
  over transients, `eddy_current_correction(fid, water_fid, remove_linear=False)` (Klose 1990; water reference with the
  gradients and timing of the metabolite scan). `remove_linear=True` moves the water line to 0 Hz: `carrier_ppm` must
  then be the ppm of water. Report `info`: `phase_term_rad`, `water_offset_hz`, `metab_shift_hz`, `weights`.
- `peaks`: dict name -> list of (ppm, protons): the number of equivalent protons of the group, from the molecule's
  structure (table cited in `--api basis_from_peaks`). `basis_protons` against `metabolite_protons` raises when a
  basis breaks the convention.
- `lcm_fit`: global shift, phase, Lorentzian and Gaussian broadening, nonnegative amplitudes, spline baseline.
  `fit['converged']` must be True (no `restarts`: not tested). Plot `fit['data']`, `fit['fit']`, `fit['baseline']`,
  `fit['residual']` over `fit['ppm']`.
- `water_amplitude`: time-zero water signal, fitted above the noise floor. `water_referenced_concentration`
  (Gasparovic et al. 2006): `fractions` and `water_contents_mM` (mmol/L; pure water 55510) per compartment (gm, wm,
  csf), relaxation per compartment and of the metabolite, proton counts, division by the tissue that holds
  metabolites (CSF has water but none). `unit='molar'`: mmol per litre of tissue; `'molal'`: mmol per kg of tissue
  water (the paper's unit). Compare with literature in the same unit.
- Validate first: simulate a voxel of known concentrations with what the basis lacks: extra broadening, a
  time-varying phase on both series (e.g. 2 pi 16 Hz 0.12 s (1 - exp(-t / 0.12 s))), coil phases, drift, noise,
  scale factors. Run the chain with and without `eddy_current_correction`: the concentrations return only with it
  (`test_mrs_lib.py`: choline 21 % low without).
- Standalone entrypoint: copy the tested block with `inline_helpers.py` (command in `SKILL.md`):
  `mrs_lib.py preprocess_svs basis_from_peaks lcm_fit water_amplitude relaxation_attenuation water_referenced_concentration`
