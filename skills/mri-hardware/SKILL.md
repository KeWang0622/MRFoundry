---
name: mri-hardware
description: >-
  Read before any MR hardware or safety calculation: B0 field maps and
  shimming with current limits, gradient and RF coil fields, B1+rms and SAR
  (IEC 60601-2-33), dB/dt and nerve stimulation, receiver noise and SNR, low-
  field and open-source consoles. Prevents silent errors in units, frames,
  field components, harmonic normalization, bounded optimization and limit
  definitions. Ships tested SI helpers checked against analytic cases. Not
  clinical advice.
metadata:
  author: Ke Wang
  version: "0.14.0"
---

# MRFoundry: MRI Hardware and Safety

Hardware numbers are useful only with their units, conventions and a check. Import the tested helpers of
`scripts/mrfoundry_hwlib.py` (numpy/scipy, SI units) instead of re-deriving them. Do not cat the source:
`python .agents/skills/mri-hardware/scripts/mrfoundry_hwlib.py --api` lists every helper with its first sentence, and
`--api <function>` prints its contract (each argument with unit and axis order, the return value, the sign
convention). `scripts/test_hwlib.py` shows each helper on an analytic case.

## Route

| Task | Use (`mrfoundry_hwlib.py`) |
|---|---|
| Field map from multi-echo phase (nonzero phase0, uneven echo times) | `fieldmap_multiecho(phase, te, magnitude, max_abs_hz)`. Sign: phase(TE) = phi0 + 2π f TE, so f > 0 means the phase grows with TE. `te` in seconds, echo axis last. The closest echo pair (spacing d) sets the range \|f\| < 1/(2d); `max_abs_hz` widens it for uneven echo times only and never clips; beyond the range also unwrap spatially |
| Off-resonance correction of a long readout with that map | `offres_least_squares` of `mri-reconstruction` (in `mri-reconstruction/scripts/mrfoundry_reconlib.py`, next to `smooth_field`; arguments by `--api`). `phase_sign=+1` is right when the echo images and the readout come from the same demodulated signal (same reader, no conjugation in between); if not, find the sign on a voxel of known offset |
| Shim basis at voxel positions | `voxel_world_coords(affine, shape, frame="RAS")` (full affine, mm to m; `rotation` takes the matrix to the device frame of vendor shim terms), then evaluate the vendor's polynomials there; `solid_harmonics`, `fit_harmonics` for analysis (a coefficient is the term's value where polynomial / r0^l = 1, not "the field at r0" of every term) |
| Optimal shim currents within limits | `shim_currents(field, mask, channel_maps, max_abs=..., current_during_acquisition=I_acq)` returns the currents that CANCEL `field`: absolute currents, `delta_currents`, `frequency_adjust` (= -offset) and the optimality report `kkt`; `lower`, `upper` for unequal limits, `total_abs_limit` for a shared supply, `as_json=True` for a report |
| Any bounded least-squares fit you wrote yourself | `bounded_lsq_kkt(A, b, x, lower, upper)` must return ok (`b` is the target: -field for a shim; a fitted offset is a column of ones in `A`) |
| Coil fields, gradient efficiency and linearity | `biot_savart`, `circle_path` (`normal` sets the loop axis), `loop_bz_on_axis`, `finite_solenoid_bz_center`, `gradient_metrics` |
| RF exposure | `b1_rms(b1, dt, period_s=TR)` for one period given without its dead time (a `window_s` longer than the array only warns and returns the rms of the array), `b1_rms_of_train`, `rf_energy`, `b1_for_flip` (rotating component: a linear coil field B holds B/2), `sar_scale`, `iec_sar_limits(mode)` (whole body, head, partial body, local 10 g), `time_averaged_sar(sar_series_w_per_kg, dt, window_s, outside="zero")` |
| Gradient safety | `slew_rate`, `dbdt_at_radius`, `effective_stimulus_duration(g, dt, min_step)` (IEC t_s,eff; `min_step` above the ripple of a measured waveform), `pns_threshold_dbdt`, `iec_dbdt_limit`; rheobase here is a dB/dt in T/s |
| Safety numbers of an exported Pulseq file (B1+rms, B1 peak, gradient rms, ramp PNS, crusher moments) | `pulse-sequence-design/scripts/check_exported_seq.py seq --safety --pns-rheobase .. --pns-chronaxie ..` (limits: `--b1rms-max`, `--pns-max`, ...). Its rheobase is a slew rate: T/m/s = rheobase [T/s] / radius [m]. Its ramp form takes the duration of a run where the IEC form here takes peak-to-peak change / maximum slew: equal on one straight ramp, the IEC fraction larger on any other shape |
| Receiver noise and SNR | `noise_covariance` (coils first), `prewhiten(data, psi)`, `prewhitening_matrix`, `roemer_combine(coil_images, sens, psi, snr_units=True)` (noise SD 1 in the real part, the convention of `snr_units_image` in `mri-reconstruction`; the default call is that value / √2), `rss_combine`, `snr_scale`, `thermal_noise_vrms`, `cascade_noise_figure` |

Derivations, standard values and references: [computations](references/computations.md).

## Checks that prevent silent errors

1. **Write the convention down before computing**: units (T, mT, µT; Hz, ppm; mT/m vs G/cm; per ampere),
   frame and axis (z = bore axis; world RAS+ from the NIfTI affine), field component (Bz vs |B|), region of
   interest, and which limit (6-min vs 10-s SAR, peak vs RMS, normal vs first-level mode).
2. **Field-model bookkeeping for shimming**: the measured map already contains the field of the currents that
   were on during the acquisition. Pass them as `current_during_acquisition`; without it the result is the
   change of the currents and the limits apply to the change.
3. **Read the optimality report**: `shim_currents(...)["kkt"]["ok"]` must be True, and `bounded_lsq_kkt` must
   return ok for a constrained fit of your own (column scaling left unscaled, bounds applied to scaled variables
   and sign flips all pass a "residual went down" check). Report the channels in `at_bound`.
4. **Validate the tool on an analytic case first** (loop on axis, solenoid, synthetic harmonic field, a
   rectangular RF train) and check discretization convergence before the real geometry.
5. **Use established solvers for geometry-dependent physics** (Biot-Savart for coils; full-wave EM with a
   body model for local SAR; published PNS models). Never present a uniform-body estimate as local SAR.
6. **Design inside limits with a margin** (2-5 %): size flips, pulse durations, echo counts and TR from the limit
   before building (`b1_rms_of_train`), because rounding to rasters and ramp shapes move realized values; recompute
   every reported safety number from the exported file. Simulated signals of an exported sequence come from KomaMRI
   with the replay check of `pulse-sequence-design`.
7. **Report margins and limits**: standard and edition, mode, averaging window, the PNS definition used,
   assumptions and what was not modelled. Say when a qualified MR safety expert is required.

## Before you finish

    python .agents/skills/mri-research-workflow/scripts/finish_check.py --require <every deliverable name> --brief <every request file> --json <file.json>:<entries the request names> \
        --rerun "python <entrypoint> <documented arguments with {inputs} and {out}>" --inputs <input folder> \
        --check "python <your script of check 4: one PASS or FAIL line per comparison with the analytic case>"

For a delivered map (field map in Hz, B1 in µT) add `--range <map file>:<low>:<high>` in the unit the task asks for.

## More (open only when needed)

- Hardware chain, low-field and open-source consoles, coil and shim design tools, MR safety references:
  [hardware guide](references/hardware.md) (the former [landscape](references/landscape.md) page points to it).
- Citations: [reading list](references/reading-list.md). Setup problems:
  [tool setup guide](../mri-research/references/tool-setup.md). Project notes (only with `.mrfoundry/INDEX.md`):
  [project memory](../mri-research/references/project-memory.md).
- Waveforms: `pulse-sequence-design`. Reconstruction: `mri-reconstruction`.
