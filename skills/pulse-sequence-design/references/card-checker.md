# Card: the exported-sequence checker

    C=.agents/skills/pulse-sequence-design/scripts/check_exported_seq.py
    python $C --spec-template > spec.json   # every key, its meaning
    python $C file.seq --spec spec.json --strict

[`check_exported_seq.py`](../scripts/check_exported_seq.py) reads the `.seq` back (pypulseq, numpy). A spec key is
the long flag with `-` as `_` (`"te": [0.005]`, `"monopolar": true`); command-line flags override the file.
Python: `measure(seq_path, te=...)` -> `(report, checks)`.

Lines: PASS, FAIL, WARN, NOT CHECKED. Last line: `VERDICT: PASS`, `VERDICT: FAIL` or
`INCOMPLETE: <names>`. Exit 0 = no FAIL, 1 = FAIL, 2 = INCOMPLETE under `--strict`. NOT CHECKED names an
expectation that applies to this file and was not given: give it or waive it (`--not-required NAME`).
An expectation with nothing to measure (`--ti` without an inversion pulse) is a FAIL.

| Item | What is measured | Key (waiver) |
|---|---|---|
| TE | excitation centre -> echo: k-centre crossing of each ADC (window centre if k is static) | `te`, one per echo; `epi`: one per train |
| TR, TI | excitation centre spacing (per slice); inversion centre -> next excitation centre | `tr` (every interval), `ti` |
| Echo spacing | time between consecutive echoes of one excitation | `echo_spacing` (equal), `max_echo_spacing` |
| Flip | excitations with an ADC; refocusing pulses; 0.25 deg | `flip`, `refocus_flip` |
| Slice | small-tip FWHM of the excitation within 20 % | `slice_thickness` |
| Through-slice | kz at the echo x thickness = cycles; WARN below factor 0.99, FAIL at 1 cycle | `min_slice_signal` (0 waives) |
| RF phase | quadratic increment; linear step | `rf_spoil`, `rf_phase_cycle` |
| Receive phase | ADC phase - excitation phase equal in every readout, when RF phases vary | (`receive_phase_in_recon`) |
| Spin echo | spin-echo time (2 x refocusing centre - previous echo) minus k-centre crossing time | (`asymmetric_echo`) |
| CPMG, crushers | refocusing pulses in quadrature with the excitation (Meiboom-Gill); moment each side, cycles/m | `cpmg`, `crusher_range` |
| Spoiler | after the last ADC: cycles per slice (z) or per voxel (in plane); after an inversion | `min_spoil_cycles`, `min_inversion_spoil_cycles` |
| Balanced | net area per TR 0 on every axis; TE = TR/2 | `balanced`, `te_half_tr` |
| Sampling | readout step <= 1/FOV; reach >= (N/2 - 1)/FOV per axis (tolerance 1/N); a readout within 0.5/FOV of k = 0 | `matrix` + `fov` (`centre_not_sampled`) |
| Parallel lines | samples on (i - n//2)/FOV; every (ky[, kz]) grid line acquired | `n_lines`, `monopolar`, `kx_cover` |
| Radial; spiral | largest angle between neighbouring spokes x reach; largest radial spacing between turns. In 1/FOV, judged only with a limit; neither measurable: `NOT CHECKED max_gap`, no key needed | `max_gap` |
| Counts | acquisitions per line or path; ADC events | `line_repeats`, `n_adc` |
| Steady state | first acquired excitation against the spoiled steady state | `t1` + `steady_state_tol` |
| Limits | peak gradient and slew; WARN within 2 % | `max_grad`, `max_slew` |
| Dead times | RF and ADC delays in their blocks | `rf_dead_time`, `rf_ringdown_time`, `adc_dead_time` |
| Safety | B1 rms and peak, gradient rms, ramp PNS | `safety` and its limits (`-h`) |

Always judged: Pulseq timing on the file's own raster times, gradient continuity at block borders, slice
gradient on at selective RF centres.

**Timing tolerance.** Pass the timing tolerance of the request as `time_tol` (s): PASS or FAIL. Without it
1 us passes, more than one block raster of the file FAILs, and a deviation in between gets no verdict:
`NOT CHECKED time_tol`, INCOMPLETE (`--not-required time_tol`: WARN). An ADC without gradient adds half a
dwell (TE, spin echo): the checker reads the window centre; an echo on a sample is half a dwell away.
`split_interval` or `adc_shift` of `mrfoundry_seqlib.py` removes a 5 us deviation.

Units: s, m, deg, mT/m, T/m/s, cycles/m; `--json`: all measured values.
