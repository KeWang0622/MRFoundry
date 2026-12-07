# Card: recovery check of a delivered map (`recover_check.py`)

It plants a known map in a copy of your inputs, runs your delivered entrypoint on it and compares.

    python .agents/skills/quantitative-mri/scripts/recover_check.py --template decay|recovery|adc > recover.json
    python .agents/skills/quantitative-mri/scripts/recover_check.py recover.json

Fill every `<...>` of the template. Paths are relative to the current folder (or `--root DIR`). `tol_rel`
has no default: state the relative error your study accepts. `noise_sigma`: SD of one real component of the
noise in signal units (`null`: none). `"delivered": null` runs the entrypoint once on the unchanged inputs. A unit
may be a number: its size in s, 1/s, s/mm2 or mm2/s. Files: `.npy`, `.npz`, `.json`; NIfTI needs
`nibabel`.

## Filled declarations

`decay`, S = S0 exp(-t/T) (T2, T2*; `"estimate": "rate"` for R2, R2*):
```
{"model": "decay", "estimate": "time",
 "entrypoint": "python decay_fit.py {inputs} {out}", "inputs": "inputs",
 "signal": {"file": "echoes.npy", "key": null, "axis": -1, "kind": "magnitude"},
 "protocol": {"file": "te.json", "key": "te_list", "unit": "ms"},
 "result": {"file": "t2.npy", "key": null, "unit": "ms", "delivered": "outputs/t2.npy"},
 "noise_sigma": 12, "tol_rel": 0.05}
```
`recovery`, S = a - b exp(-t/T1); `b_over_a` is the b/a your fit assumes (2 inversion, 1 saturation):
```
{"model": "recovery", "estimate": "time", "b_over_a": 2,
 "entrypoint": "python recovery_fit.py {inputs} {out}", "inputs": "inputs",
 "signal": {"file": "ir.npz", "key": "ir", "axis": 0, "kind": "signed"},
 "protocol": {"file": "ir.npz", "key": "ti", "unit": "s"},
 "result": {"file": "maps.npz", "key": "t1", "unit": "s", "delivered": null},
 "noise_sigma": 3, "tol_rel": 0.05}
```
`adc`, S = S0 exp(-b D):
```
{"model": "adc",
 "entrypoint": "python diffusion_fit.py {inputs} {out}", "inputs": "inputs",
 "signal": {"file": "dwi.npy", "key": null, "axis": 3, "kind": "magnitude"},
 "protocol": {"file": "scan.json", "key": "acq/bvals", "unit": "s/mm2"},
 "result": {"file": "adc.npy", "key": null, "unit": "um2/ms", "delivered": "outputs/adc.npy"},
 "noise_sigma": null, "tol_rel": 0.1}
```

## Reading the lines

- `READ ... PLANTED ...`: check file, axis and units. Planted: 10th to 90th percentiles of your delivered map.
- `orientation`: FAIL names the transpose or flip between signal and map; fix the saved axis order.
- `factor`: estimate / planted per region. "a power of 1000": map or protocol is not in the declared unit. "a
  scale": a constant (log10 for ln, a factor 2).
- `bias`: median estimate / planted - 1 per region against `tol_rel`. "comes from the noise": the fit is biased at
  your SNR (magnitude data: model the noise floor or drop samples near it). "there without noise": the
  fit's model or timing is not the declared equation. WARN: noise or left-out voxels may explain it.
- `protocol dependence`: protocol values scaled in the copied file, same signal. FAIL: the entrypoint does not
  read them from the input folder. `NOT CHECKED`: declared inline as `"values"`.
- `WARN resolution`: at this noise the protocol does not fix the delivered values to `tol_rel`. `WARN coverage`:
  voxels estimated on the real data got no estimate on the planted copy; check `noise_sigma`.
- Last line, exit status: `RECOVERY PASS` 0; `RECOVERY FAIL` 1 (fix the entrypoint, not the declaration);
  `NOT CHECKED: ...` 0 if nothing could be compared (no PASS or FAIL line; `--strict`: 2); `DECLARATION NOT
  USABLE` 2. WARN lines do not fail.

## Limits

A PASS proves the entrypoint on the planted case at the operating point, not the result on the real data. Not
planted: a second component, B1, partial volume, motion, noise that varies over the image. A noise bias is tested at
the delivered values; if those are biased upwards, the true ones are biased more. A map on another grid than the
signal (cropped, resampled) cannot be compared: `NOT CHECKED`; add `--range` to the finish check.
