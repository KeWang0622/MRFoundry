# Card: rules per family, and what checks each

Builder: the `mrfoundry_seqlib.py` function that follows the rule. Key: the spec key of
[the checker](card-checker.md) that measures it. "Not checked": no item measures it; simulate the exported file
([simulator](card-simulator.md)).

| Family | Rule | Builder | Key |
|---|---|---|---|
| Any | TE = excitation centre -> k = 0 sample; TR = spacing of excitation centres | all | `te`, `tr`, `time_tol` |
| Any | no ADC in a dummy or preparation cycle (it counts as an acquisition); every line the stated number of times; 3D: each cycle its own partition | `line_loop` | `line_repeats`, `n_adc`, `matrix` |
| Any | arbitrary gradients (spirals) start and end at 0 with explicit `first=0, last=0`, or at the value of the neighbouring block | none | continuity: always judged |
| Slice selection | sinc or SLR pulse WITH its slice gradient, then the rephaser; a hard pulse is non-selective | `slice_selective_excitation` | `slice_thickness`, `min_slice_signal` |
| Spoiled GRE | quadratic RF spoiling; each ADC takes the phase of its excitation; spoiler after the last ADC; monopolar multi-echo needs flyback; dummies until steady state (`dummy_count`) | `cartesian_gre`, `radial_gre` | `rf_spoil`, `min_spoil_cycles`, `monopolar`, `t1` + `steady_state_tol` |
| Inversion recovery, MP-RAGE | TI = inversion centre -> excitation centre (MP-RAGE: the excitation of the central k-space line); the same timing in every cycle, dummies too; spoil after the inversion; fit a + b exp(-TI/T1) or a dictionary of the exact timing | `ir_gre` | `ti`, `tr`, `min_inversion_spoil_cycles`. Not checked: the tissue null and a signal that no longer changes from cycle to cycle: simulate one column of spins through the slab (point spins keep coherent echoes under a constant spoiler: vary its moment or the RF increment if the null fails) |
| Spin echo, TSE, CPMG | refocusing centre at TE/2 (ESP/2); refocusing phase = excitation +/- 90 deg; equal crushers on both sides, inside the range with margin; rewind each phase encode before the next refocusing pulse | `spin_echo`, `cpmg`, `refocusing_blocks` | echo on the k = 0 sample: always judged; `cpmg`, `crusher_range`, `refocus_flip`. Not checked: steady state of a train (dummy shots without ADC) |
| Balanced SSFP | zero net area per TR on every axis; TE = TR/2; RF phase 0/180 deg with matching ADC; catalyze or use dummies | `bssfp` | `balanced`, `te_half_tr`, `rf_phase_cycle`. Not checked: the approach to steady state |
| EPI | TE to the kx = ky = 0 sample of the train; equal echo intervals; odd lines traverse the same grid backwards; no ramp sampling unless allowed | `epi`, `add_epi_readout` | `epi`, `te`, `echo_spacing`, `matrix` + `fov`, `kx_cover` |
| UTE half pulse | two half-pulse acquisitions per spoke with opposite slice-gradient polarity, added as complex signals; each half pulse on the plateau with `center=` at its last sample; one lobe then cancels the area after the RF centre, so the readout starts at kz = 0; first ADC sample at k = 0 | none | gradient on at the RF centre: always judged; `n_adc`, `adc_dead_time`. Not checked: the summed slice response (simulate spins along z through both acquisitions) |
| Diffusion SE-EPI | b-matrix from the exported waveforms with the effective gradient (sign inverted after each refocusing pulse); the same crushers in every volume, b = 0 too; refocusing slab wider than the excited slice when spins extend beyond it; dummies before the first volume unless TR >> T1 | none | `te`, `crusher_range`. Not checked: the b-matrix. Point spins do not diffuse: without diffusion weighting every volume must give the same simulated signal |

**Margins.** Design 2-5 % inside every limit and range: raster rounding moves areas, timing and slew, and the
checker WARNs within 2 % (builders: 5 %). Report safety values measured from the export:
`safety` with `b1rms_max`, `b1peak_max`, `grms_max`, `pns_rheobase`, `pns_chronaxie`, `pns_max`.
