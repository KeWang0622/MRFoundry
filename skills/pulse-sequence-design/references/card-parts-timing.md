# Card: parts with anchor times, timing helpers, units

    python .agents/skills/pulse-sequence-design/scripts/mrfoundry_seqlib.py --api NAME  # the contract of a part

Import with `sys.path.insert(0, '.agents/skills/pulse-sequence-design/scripts')`. The family builders
([card](card-builders.md)) are made of these parts only.

## Parts (each returns its events and an anchor time)

- RF: `slice_selective_excitation` returns `(rf, gz, rephase_area)`; `match_fwhm=True` makes the small-tip FWHM equal
  the request (without it: 0.4 % low at `tbw=4`, 20 % high at `tbw=2`); `slice_fwhm(rf, gz)` measures it.
  `phase_offset` is in radians. `hard_pulse`, `refocusing_blocks` (180 deg between two equal crushers).
- Readout: `centered_readout` returns `(read, adc, pre_area)`; `radial_spoke`; `add_epi_readout`;
  `phase_encoding` returns `(g_encode, g_rewind)`. Required k position per sample: `oversample=1, extra=0`. An
  interval of k to cover with a bounded step: `oversample=2, extra=1` (exactly n samples sit ON the ends, and the
  6-digit amplitudes of a `.seq` break that about half the time).
- EPI: `(extra + oversample*(nx//2) + 0.5) * dwell_s` must be a whole number of us (a dwell that is an even number
  of us always is); other dwells are refused: the two readout polarities could not share one k grid with
  equal echo intervals.
- Loops: `line_loop(n_lines, dummies)`; `dummy_count(flip_deg, tr_s, t1_s, fraction)` = excitations until a spoiled
  gradient echo is within `fraction` of its steady state (bSSFP and echo trains: simulate one column of spins).
- Anchors: `rf_center_time(rf)`, `adc_sample_time(adc, index)`. Spoiling: `RFSpoiler`, `spoiler_area(cycles, length_m)`.

## Timing

A block lasts as long as its longest event and starts on the 10 us block raster; RF and ADC delays have a 1 us
raster. So a time off the block raster is met by a delay block plus a shift inside the next event.

- `Timeline(system)`: `add(*events, exc=rf_center_time(rf))` adds a block and records an anchor;
  `wait('exc', te_s, ahead_s=k0)` adds the delay so that the point `ahead_s` into the next block lies `te_s` after
  the anchor; `wait('exc', tr_s, spoiler, ahead_s=c_rf)` closes a TR with the spoiler in the closing block. Both
  raise with the shortfall in us; `interval('exc', 'echo')` returns what was built.
- `reach_interval(target_s, fixed_s, system)` returns `(delay_s, shift_s)`: give `shift_s` to the event that ends
  the interval (`adc_shift`, `shift_s`; `center_shift`, not for a selective refocusing pulse: unbalanced slice
  gradient). `split_interval` shifts the excitation that starts it.
- `fill_block(target_s, elapsed_s, *events)`: the closing block of an interval, events plus delay; raises when
  the events exceed the time left. `fill_delay` alone does not see a spoiler in its block.
- Units: `mT_m_to_Hz_m`, `Hz_m_to_mT_m`, `mT_m_s_to_per_m`, `per_m_to_mT_m_s` (Pulseq: Hz/m and 1/m);
  `shortest_trapezoid(area_per_m, system)`, `shortest_readout(n, fov_m, dwell_s, system)`.

## A new family from the parts

    import pypulseq as pp; from mrfoundry_seqlib import *
    te_s, tr_s = 4.0037e-3, 12e-3
    s = make_system(); tl = Timeline(s); rf, gz, reph = slice_selective_excitation(s, 15, 5e-3, match_fwhm=True)
    c = rf_center_time(rf); k0 = adc_sample_time(centered_readout(s, 64, 0.2, 2e-5)[1], 32)
    _, sh = reach_interval(te_s, pp.calc_duration(rf, gz) - c + 1e-3 + k0, s, what='TE')
    read, adc, pre = centered_readout(s, 64, 0.2, 2e-5, adc_shift=sh)
    trap = lambda axis, area: pp.make_trapezoid(axis, area=area, duration=1e-3, system=s)
    for line in line_loop(1, dummies=2):
        tl.add(rf, gz, exc=c); tl.add(trap('x', pre), trap('z', reph))
        tl.wait('exc', te_s, ahead_s=k0 + sh, what='TE')
        tl.add(read, adc, echo=k0 + sh) if line is not None else tl.add(read)
        tl.wait('exc', tr_s, trap('z', spoiler_area(4, 5e-3)), ahead_s=c, what='TR')
    print(tl.interval('exc', 'echo'), tl.t); tl.seq.write('line.seq')
