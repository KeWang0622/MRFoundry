# Card: QSM (phase to field to susceptibility)

Helpers: `scripts/qsm_lib.py`: `run_pipeline`, `b0_dir_from_affine`, `multiecho_field_hz`, `phase_misfit_fraction`,
`pdf_background`, `vsharp`, `invert_cg_l2`, `invert_tkd`, `reference_to_roi`, `roi_means`, `synthetic_head`
(`--api <function>` prints each contract; `scripts/test_qsm_lib.py` compares the dipole kernel with the analytic
field of a magnetized sphere). Import folder: `.agents/skills/quantitative-mri/scripts`.

Conventions: volumes `[i, j, k]` in array order, multi-echo data `[i, j, k, echo]` with the echo axis LAST; `te` in
seconds; phase in radians with phase(TE) = phase0 + 2 pi f TE; `voxel_size_mm` along the array axes; `b0_T` in tesla
(or `imaging_frequency_mhz`); `b0_dir` = B0 in ARRAY-axis components; fields in Hz, chi in ppm. `te` above 1 s, a
field above 25 T or the echo axis first raise a `ValueError` that names the unit or layout.

    b0_dir = b0_dir_from_affine(affine)       # NIfTI or DICOM affine; (0, 0, 1) only for an untilted axial volume
    out = run_pipeline(magnitude, phase_rad, te, mask, voxel_size_mm, b0_dir, b0_T, rois, reference_label)
    assert out['field_ok']                    # phase_misfit_fraction < 0.01; if not, field map and chi are wrong
    means = roi_means(out['chi_ppm'], rois, mask)                  # {label: (mean ppm, n_voxels)}

First run the self-test with the data's own acquisition (voxel in mm, TE in seconds); it must PASS:

    python qsm_lib.py --selftest --shape NI NJ NK --voxel VI VJ VK --b0-dir BI BJ BK --b0 TESLA --te TE1 TE2 ...

The default-geometry self-test hid a field-map failure seen only with other echo spacing and grids. It prints one
PASS or FAIL line per comparison (deep local field correlation at least 0.9, phase misfit below 0.01), the chi
scale without a verdict (far from 1: see step 5), the verdict last, and exits 1 on FAIL. A grid above 200000
voxels is cropped and the first line says whether the synthetic head is cut (then a PASS says less);
`--max-voxels N` runs more.

## Steps and checks

1. Phase in radians from the stored scaling; apply the stated sign convention (negate the phase for
   phase = -2 pi f TE: the misfit cannot tell, chi changes sign).
2. `multiecho_field_hz`: phase0 removed by division by the first echo; the shortest echo difference is unwrapped
   inside the mask only (`mask_unwrap`, default), later echoes temporally. Field in Hz; `phase_misfit_fraction`
   < 0.01 (`run_pipeline` returns it with `field_ok` and warns otherwise). `method='laplacian'` leaks noise and
   steep fields into the brain; `method='temporal'` aliases when |f| > 1/(2 dTE_min).
3. `pdf_background` (projection onto dipole fields) removes air and sinus fields; `vsharp` is faster and weaker
   with strong external sources. Values are reliable a few mm inside the mask; judge deep regions.
4. `invert_cg_l2` (data term inside the mask, gradient regularization `lam`); `invert_tkd` as a check. B0 direction
   in the ARRAY axis frame (an oblique slab is not (0, 0, 1): `affine=affine` with `b0_dir=None`, or
   `b0_dir_from_affine`) and physical voxel sizes in the kernel (a size outside 0.02 to 20 mm warns).
5. **Scale.** The susceptibility step of an object comes back low, and `lam` does not recover it. Analytic sphere,
   1.5 x 1.5 x 2 mm voxels, 3 T, mask radius 30 mm: 0.94, 0.90, 0.73, 0.69 of the true step for radii 4, 6, 9,
   14 mm from `invert_cg_l2` on the true local field (`lam` 5e-5 to 5e-3: within 0.03; mask radius 20 or 45 mm at
   radius 9 mm: 0.65 or 0.80), and 0.94, 0.89, 0.70, 0.49 from `run_pipeline` with a background source. The factor
   for your geometry is the "chi scale relative to truth" line of the self-test (on `synthetic_head`): state it
   with reported values.
6. `reference_to_roi(chi, rois, reference_label, mask)` (e.g. ventricular CSF) and `roi_means`. A label without a
   voxel inside the mask raises a `ValueError`: a missing reference region is not a reference of 0.
