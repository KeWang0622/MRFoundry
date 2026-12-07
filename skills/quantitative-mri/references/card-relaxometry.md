# Card: relaxometry (T1, T2, T2*, VFA, dictionaries, EPG)

Helpers: `scripts/qmri_fit.py`: `fit_monoexp`, `fit_inversion_recovery`, `fit_vfa`, `fit_dictionary`,
`epg_t2_dictionary`, `epg_cpmg`, `ernst_signal`, `ir_signal`, `bssfp_signal` (`--api <function>` prints each
contract; worked examples: `scripts/test_qmri_fit.py`). Import folder: `.agents/skills/quantitative-mri/scripts`.

Conventions: contrast axis (echo, TI, flip angle) LAST, `[..., n]` (a wrong place raises `ValueError`); a map
comes back in the time unit of `te`, `ti` or `tr`; angles in degrees; `b1` = actual / nominal flip angle;
`noise_sigma` = SD of ONE real noise component; NaN outside `mask`.

    s0, t2 = fit_monoexp(te, images, mask, noise_sigma=sigma, n_channels=1, floor='power')   # T2 or T2*; R2* = 1 / t2
    t1, a, b = fit_inversion_recovery(ti, images, mask)                     # S = a + b exp(-ti / T1)
    t1, m0 = fit_vfa(flip_deg, tr, images, mask, b1=b1_map)
    D, P = epg_t2_dictionary(n_echoes, esp, t2_grid, b1_grid, t1=t1_sample)                  # rows of P: (T2, B1)
    par, scale, corr = fit_dictionary(images, D, P, mask, noise_sigma=sigma, n_channels=1, interpolate=True)

## Checks

1. **Echo images first.** Combine coils with the SAME phase-preserving weights for every echo (`sense_combine` in
   `mri-reconstruction/scripts/mrfoundry_rawrecon.py`), then fit. A root-sum-of-squares (RSS) log-linear fit
   overestimates T2 by several percent (8 channels, last-echo SNR 3, no `noise_sigma`: 48 % long).
2. **Noise floor.** Low SNR at late echoes lengthens T2. Pass `noise_sigma` and `n_channels` to `fit_monoexp` or
   `fit_dictionary`: `n_channels=1` with the sigma of the combined image after `sense_combine`; for RSS the
   number of channels, with the sigma of one real component of each prewhitened channel (8-channel RSS with
   `n_channels=1`: still 12 % long). In `fit_monoexp` add `floor='power'`: the default `'root'` over-corrects
   (median T2 error at last-echo SNR 3: +3 % without sigma, -3 % with `'root'`, -0.5 % with `'power'`).
3. **Fat.** Tissue with fat: R2* from `fit_fat_water(...)['r2s']` ([water-fat](card-water-fat.md)), not from
   `fit_monoexp`.
4. **Inversion recovery.** Pass complex images when you have them: each voxel is phased from its own samples
   (no phase reference, no TI past the null). Magnitude images need 4 or more TIs. `t1_range` is in the unit of
   `ti` (default seconds; for ms `t1_range=(20, 6000)`). A warning counts voxels at an end of `t1_range` (bounds,
   not values). `a` and `b` absorb imperfect inversion and incomplete recovery for one saturating readout
   per inversion (closed form: `ir_signal(ti, t1, tr=TR)`, never `recovery=TR`). Readout trains or other
   perturbations: fit a simulation of the exact timing with `fit_dictionary`.
5. **VFA.** `fit_vfa` needs `b1`: a flip angle 10 % off moves T1 by 19 to 21 %. It assumes ideal spoiling: check
   with a Bloch simulation of your RF spoiling.
6. **Multi-echo spin echo.** Refocusing below 180 degrees: stimulated echoes bias a mono-exponential T2. Use
   `epg_t2_dictionary` with the sample's own T1 and `esp`, `t2_grid`, `t1` in ONE unit (default `t1=1.0` = 1 s;
   `esp` in ms with it warns). Angles a and 360 - a give identical trains: keep `b1_grid` on one side of the
   180-degree value unless a B1 map exists, and let it reach the lowest B1 expected.
7. **Dictionary.** `interpolate=True` returns values between nodes (largest T2 error on an 80-node grid 1.7 %,
   0.03 % with it): do not write a per-voxel refinement. A truth outside the grid returns the edge value: count
   voxels at the first and last grid value. A voxel of zeros or with a NaN sample returns NaN. `chunk=1000`:
   1000 voxels per block (memory).
8. **Validate.** Simulate your timing on known values by a route that shares no code with the fit (closed form,
   Bloch loop), add noise at the measured SNR, fit, compare. Then `finish_check.py --range <map>:<low>:<high>`.
