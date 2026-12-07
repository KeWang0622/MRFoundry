# Card: water-fat separation, PDFF, R2*

Helpers: `scripts/fatwater_lib.py`: `fat_offsets_hz`, `fit_fat_water`, `fat_fraction` (`--api <function>` prints
each contract; example: `scripts/test_fatwater_lib.py`). Import folder:
`.agents/skills/quantitative-mri/scripts`.

Conventions: complex echo images `[n_echo, ...]` with the echo axis FIRST (the other modules of this folder keep it
last: `np.moveaxis(x, -1, 0)`); `te_s`, `tr_s` and T1 in seconds; field strength in tesla, or the imaging frequency
the scanner stores in MHz; fat offsets relative to water, main peaks NEGATIVE; `sign=1` when the phase of a spin at
offset f grows as +2 pi f TE. Wrong layout, TE above 1 s or a field above 25 T raise a `ValueError` that names it.

    off = fat_offsets_hz(b0_t=3.0)  # six-peak default
    off = fat_offsets_hz(imaging_frequency_mhz=freq_mhz)  # imaging frequency of the scan's header
    off = fat_offsets_hz(3.0, peaks_ppm, reference_ppm=4.7)  # supplied spectrum in absolute ppm: give the water shift
    res = fit_fat_water(signal, te_s, off, amplitudes, mask=mask, sign=1)  # amplitudes of the SAME peaks
    pdff = fat_fraction(res['water_real'], res['fat_real'], flip_deg, tr_s, t1_water_s, t1_fat_s, b1)  # percent
    r2s, field_hz, residual = res['r2s'], res['field_hz'], res['residual']  # 1/s, Hz, relative

## Checks

1. **Images first.** `mri-reconstruction/scripts/mrfoundry_rawrecon.py`, on k-space: undo readout reversal of
   bipolar echoes, prewhiten, `remove_readout_oversampling` (crops the image, not k-space). `ifft2c` to
   images, combine coils with ONE set of phase-preserving weights for all echoes (`sense_combine`, maps from the
   first echo or the ACS).
2. **Spectrum.** Use the spectrum supplied with the data (`peaks_ppm`, `amplitudes`); otherwise the six-peak
   default (`FAT_PPM_REL_WATER`, `FAT_AMPLITUDES`; Hamilton et al., NMR Biomed 2011). `fat_offsets_hz` warns when
   every peak is positive and `reference_ppm` is missing (absolute shifts taken as relative ones).
3. **Swaps.** Pure fat at field f fits almost as well as pure water at f plus the main fat offset; voxelwise
   minima swap water and fat in isolated high-fat regions, most often at 1.5 T or with few echoes.
   `fit_fat_water` (multi-peak fat, common R2* and field) chooses among field-map candidates with a smooth
   field. It needs at least 4 echoes with R2* free (3 echoes: `r2s_grid=[value]`).
4. **Field range.** With uniform echo spacing `field_hz` is defined modulo 1/dTE and comes back wrapped; PDFF and
   R2* do not depend on the alias. With non-uniform spacing pass `field_range_hz=(lo, hi)` when the field can
   exceed 0.5/min(dTE): at 1.2 and 1.8 times that limit, 4 % and 30 % of the voxels of a test object were off by
   more than 5 points.
5. **Sign and fit quality.** Convention unknown: fit with `sign=1` and `sign=-1` and keep the lower median
   `res['residual']` (0.004 against 0.09 on test data with SNR 500). `res['r2s_at_grid_edge']` marks R2* at an end
   of `r2s_grid` (default 0 to 400 1/s), where R2* and PDFF are biased; above 5 % of the mask a warning says so:
   pass a wider grid, e.g. `r2s_grid=np.linspace(0, 1000, 51)`.
6. **PDFF.** Give `fat_fraction` the REAL maps `water_real`, `fat_real` (common phase removed: unbiased near 0 %
   and 100 %, unlike |F| / (|W| + |F|); complex input: magnitudes and a warning). Pass `flip_deg`,
   `tr_s`, `t1_water_s`, `t1_fat_s` and `b1` (actual / nominal flip) to remove the spoiled-GRE T1 and flip-angle
   weighting (a time above 100 warns: seconds); omit them only when the protocol is proton-density weighted. `res['pdff_uncorrected']` is the
   signal fraction. Unit and scale: `finish_check.py --range <map>:0:100`; accuracy: check 7.
7. **Validate** on a simulated phantom with vials from 0 to 100 % fat at the task's field strength and echo times,
   built from the closed-form signal of the module docstring (`python fatwater_lib.py --api`), not with
   `fat_basis`. Data without noise are fine.
