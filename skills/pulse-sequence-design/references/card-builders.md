# Card: family builders and the build command

    L=.agents/skills/pulse-sequence-design/scripts/mrfoundry_seqlib.py
    python $L build --list                                   # families, arguments, defaults
    python $L build spin_echo --out se.seq nx=64 te_s=0.025 tr_s=0.2
    python $L --api spin_echo                                # every argument with its unit, the return value

`build` writes `se.seq` and `se.spec.json` (what the file was built for, in the checker's spec format) and prints
the realized timings; system limits are arguments too (`max_grad_mT_m=50 max_slew_T_m_s=200`). From Python:
`seq, info = spin_echo(te_s=0.025, tr_s=0.2)`, then `export(seq, info, path)`. `info` holds the realized `te_s`,
`tr_s`, `slice_fwhm_m`, `duration_s`, `n_adc` and `spec`. Arguments are SI with the unit in the name.

| Family | What it builds | Timing arguments |
|---|---|---|
| `cartesian_gre` | 2D RF-spoiled gradient echo, `dummies` excitations without ADC first | `te_s`, `tr_s` |
| `radial_gre` | golden-angle spokes, RF-spoiled | `te_s`, `tr_s` |
| `ir_gre` | hard inversion, one line per period, one image per TI | `ti_s` (one or several), `te_s`, `period_s` |
| `bssfp` | balanced, TE = TR/2, RF phase 0/180 deg with matching ADC | `tr_s` |
| `spin_echo` | 90 deg, crushed selective 180 deg at TE/2 | `te_s`, `tr_s` |
| `cpmg` | hard 90 deg, `n_echo` hard 180 deg, one ADC window per echo, no image | `echo_interval_s` (multiple of 2 us); it and `crusher_area_per_m` have no default: `build --list` shows `=REQUIRED` |
| `epi` | single-shot gradient-echo EPI, equal echo intervals | `te_s`, `echo_interval_s` |
| `gre_line` | sampling example (`oversample`, `extra`), no spoiling | `te_s` |

A builder meets each requested time within 1 us or raises `ValueError` with the shortfall, e.g.
`TR: requested 6.0000 ms, shortest feasible 6.8500 ms: short by 850.0 us`. A `prephaser_s`, `spoiler_s` or
`crusher_s` too short for its gradient area raises with the shortest duration that works. Gradients are designed
5 % inside the amplitude and slew limits; the slice FWHM equals `slice_thickness_m`. Not shipped: turbo spin echo, spiral,
diffusion, 3D and multi-echo files: compose them from the parts.

**The spec.** `se.spec.json` holds what the file was built for: `te`, `tr`, `ti`, `echo_spacing`, `flip`,
`refocus_flip`, `slice_thickness`, `rf_spoil`, `min_spoil_cycles`, `matrix`, `fov`, `n_adc`, `line_repeats`,
`time_tol` 1e-6, the system limits and dead times, `min_slice_signal` 0.99. `not_required` waives what a builder
cannot know: `steady_state` (`cartesian_gre`, `radial_gre`, `gre_line`: add `t1` and `steady_state_tol` to judge
it), `max_gap` (`radial_gre`: add the limit in 1/FOV), `min_spoil_cycles` (`gre_line` has no spoiler). Add the
limits of your study (`b1rms_max`, `max_echo_spacing`, ...) to the file before the check; never loosen it.

A sequence that no family covers, or a change inside one: [parts and timing](card-parts-timing.md). One-file
delivery: `python .agents/skills/mri-research-workflow/scripts/inline_helpers.py $L spin_echo export --into build.py`
copies the builder and everything it calls into your script.
