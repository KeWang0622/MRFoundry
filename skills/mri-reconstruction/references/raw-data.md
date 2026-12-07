# Raw-data reconstruction checklist

**Summary.** Most silent failures with acquired or vendor-style k-space are conventions, not algorithms.
Record layout, k = 0 position, encoding sign, oversampling, noise covariance and sampling before
reconstructing; validate the whole chain on data simulated with an independent forward model; choose the
method and its regularization by simulated error; report SNR in defined units. Helpers:
`scripts/mrfoundry_rawrecon.py` (numpy only, `python scripts/test_rawrecon.py`) and
`scripts/mrfoundry_reconlib.py` (`python scripts/test_reconlib.py`; `nufft_least_squares` needs SigPy).
`python scripts/mrfoundry_rawrecon.py --api NAME` prints the contract of a helper.

## Helpers (mrfoundry_rawrecon.py)

| Function | Purpose |
|---|---|
| `fft2c`, `ifft2c` | centred orthonormal 2D transforms (k = 0 at n//2), as in SigPy |
| `image_from_kspace(ksp, encoding_sign)`, `direct_dft_signed` | reconstruction honouring the encoding sign; explicit-sum forward model for checks |
| `noise_covariance(noise[coil, samples])`, `scale_noise_covariance`, `noise_bandwidth`, `prewhiten` | Psi = E[n n^H]; dwell-time conversion; receiver noise bandwidth; whitening of noise, calibration and imaging data with one W |
| `remove_readout_oversampling` | crop the central FOV after the readout transform |
| `sampling_pattern(mask)`, `grappa_from_mask` | R, line offset and ACS read from the mask (outer lines only), then GRAPPA; returns (filled k-space, pattern); raises for a lattice with holes or undersampling along kx |
| `grappa_2d`, `pocs_partial_fourier`, `coil_maps_from_acs`, `sense_cg(lamda)`, `sense_combine` | parallel imaging, partial Fourier, phase-preserving coil combination ([coil, echo, y, x] with one map set) |
| `snr_units_image(coil_images, psi, n_averages, sens)` | Kellman–McVeigh SNR units (real and imaginary noise SD 1), fully sampled data |
| `pseudo_replica(..., per_component=True)` | noise map of any reconstruction as the SD of ONE real component (the `noise_sigma` of the fit helpers); the default returns the SD of the complex deviation, sqrt(2) larger for a complex image; g-factor as a ratio of two maps |
| `rank_reconstructions(candidates, truth, sens, mask, psi)` | pick method and λ by simulated error with your noise; `regions=` adds the bias and SD of each region mean, `match=` sets the SNR of the simulation to that of the data |
| `orientation_check(image, reference)` | names the flip/transpose and shift between a reconstruction and a reference; a half-FOV shift is a missing fftshift |
| `recon_check(image, truth, reference=...)` | result check of a simulated case: orientation, error without scale fit against the zero-filled `reference` (above it: FAIL, equal: WARN, below: PASS); also `python scripts/mrfoundry_rawrecon.py --recon-check` |
| `nrmse` | (error, scale): normalized error with optional scale fit |

## Conventions to establish

- **Layout**: axis order (coil, ky, kx), readout axis, where k = 0 sits. Asymmetric echoes and partial Fourier
  move the peak: locate the k-space maximum instead of assuming n//2. Acquisitions stored in chronological
  order must be placed by their encode index (and average index); never assume storage order.
- **Readout oversampling** (often 2x): `remove_readout_oversampling` before comparing with a nominal matrix.
- **Noise**: Psi from the noise scan; with samples as rows X [samples, coil] it is X.T @ X.conj() / N
  (X.conj().T @ X is conj(Psi)). Psi_imaging = Psi_noise * noise_dwell / imaging_dwell holds for a receiver
  filter flat over the sampled band; else pass the `noise_bandwidth` ratio of the noise scan.
- **Sampling**: acceleration, acquired line offset, ACS lines (integrated or separate), partial-Fourier
  coverage. Keep acquired samples; fill missing lines with GRAPPA/SENSE and asymmetric coverage with POCS or
  homodyne rather than reporting zero-filled blur.
- **FFT and scaling**: centred orthonormal transforms differ from numpy's unnormalized `ifft2` by a constant.
  State the intensity scale and the coil combination (RSS or sensitivity-weighted).
- **Encoding sign**: s(k) = Σ m(r) exp(-i2πk·r) is reconstructed by `ifft2c`; data defined with
  exp(+i2πk·r) need `fft2c` (`image_from_kspace(..., encoding_sign=+1)`). The wrong choice mirrors the image in
  both axes and shifts it by one pixel for even matrices.
- **Orientation**: confirm row/column order and flips against an asymmetric feature or reference with
  `orientation_check`; on a simulated case `recon_check` also compares the error with that of the zero-filled image.
  A [coil, ky, kx] block with fewer kx samples than coils and than ky lines looks coil-last to `grappa_2d`,
  `grappa_from_mask` and `sense_cg`: pass `check_layout=False`.

## Choosing the method and regularization

Simulate k-space from a smooth phantom (or a high-SNR reference) through your exact sampling with your
measured noise covariance, reconstruct with each candidate (GRAPPA, CG-SENSE with several λ or iteration
counts, POCS settings) and compare NRMSE against the known image: `rank_reconstructions`. Unregularized
SENSE and GRAPPA at R >= 3 amplify noise; mild Tikhonov or early stopping often wins (`sense_cg` without
`lamda` and `n_iter` stops at the lowest estimated error and prints the iterate). Images that enter one
fit together (echoes, b-values, inversion times) take ONE `n_iter`, the median of their printed iterates
rounded down, not a stop each. Regularization
shrinks: the phantom must hold structures of the size of the regions you report, and the bias of a region
mean, where noise averages out and bias does not, must be reported with it. Report the SNR cost of
acceleration with a g-factor or pseudo-replicas.

## SNR units

Prewhiten with Psi/N (N averages), combine with the sensitivity-weighted (Roemer) combination and scale by
sqrt(2) so that the real and imaginary noise each have SD 1 (Kellman & McVeigh 2005): `snr_units_image`. An
RSS of prewhitened images times sqrt(2) has the same scale at high SNR. Verify on pure noise or with
pseudo-replicas; noise measured on low-magnitude pixels of the image is biased low. This holds for
fully sampled data: after GRAPPA or SENSE at acceleration R the noise SD is g sqrt(R) times larger and varies
over the image (g >= 1), so SNR = |image| / `pseudo_replica(..., per_component=True)` of the same reconstruction.

## Non-Cartesian

`mrfoundry_reconlib.py`: `direct_dft(image, kxy_cycles_per_m, fov_m)` is the exact forward model for checks
(k in cycles/m, last axis (kx, ky); image [y, x]; plain-sum scaling, sqrt(ny nx) larger than the orthonormal
`fft2c`). `nufft_least_squares` wraps SigPy, which orders coordinates like the image axes (ky, kx) in grid
units: swapping them transposes the image; the helper converts and returns (image, residual).
Density-compensated gridding is an approximation; the least-squares solve is the model estimate, but where
the samples leave grid cells empty (`kspace_support`: the corners outside a radial or spiral disc are 21 % of
a square grid) the image depends on `lamda` and the iteration count, and unregularized iterations amplify
noise there. Called without `lamda` and `max_iter` the helper returns the iterate with the lowest estimated
error and prints its number; choose `lamda` on a simulated case (`direct_dft` of a phantom plus your noise).
The helpers raise for k in rad/m, a field of view in mm or times in ms, and warn for a k range far below the
matrix (grid units). Calibrate absolute scale on a simulated object of known magnitude, and for radial data
estimate gradient delays from the data (opposed or orthogonal spokes; BART `estdelay` implements RING) before
the final reconstruction. EPI is Cartesian: regrid ramp samples and correct Nyquist ghosts, then reconstruct
as Cartesian.

Off-resonance during long readouts (spiral, EPI):
`offres_least_squares(samples, kxy_cycles_per_m, t_s, fieldmap_hz, fov_m, phase_sign=+1)` solves with the exact
encoding including exp(phase_sign 2 pi i f t). `t_s` counts from the excitation centre, where the field-map
phase has its intercept, not from the start of the readout. `phase_sign=+1` is right for a map estimated from the
image phase of the same system, phase(TE) = phi0 + 2 pi f TE (`fieldmap_multiecho` of `mri-hardware`); the
default -1 is for a map of the opposite sign. The wrong sign doubles the blur while the returned residual
looks normal: state the sign in every call and compare with the result for a zero map. The encoding matrix is
stored as complex64 (Ns x ny x nx entries, at most 6e7: about 88 x 88 voxels with as many samples); the solve
stops at `n_iter` or `tol` and warns when `n_iter` ended it. The map must be finite (a NaN raises). A two-echo
map is noisy, and its noise goes straight into the image: smooth it with
`smooth_field(values, weights, sigma_vox)` (local-plane normalized convolution with magnitude^2 as weights,
exact for linear fields at object edges; values at zero weight are ignored). Choose `sigma_vox` and `lamda`
by simulated error against the exact reconstruction that uses the known simulated field, on an object and a
field of your own. `field_smoothing_residual(values, smoothed, noise_hz, patch_vox)` tells whether the
smoothing removed more than noise: block means of raw minus smoothed map beyond what the map noise allows.

## Standalone entrypoints

Read acceleration, ACS, oversampling, partial Fourier, coil count, dwell times and noise information from the
file or header, never from constants tuned to one dataset; rerun on a second simulated dataset with different
values, and run `finish_check.py` before finishing.
