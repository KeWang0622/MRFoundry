# Hardware and safety computations: formulas, conventions and sources

All quantities in SI units. Functions refer to `scripts/mrfoundry_hwlib.py`; `--api <function>` prints the
contract of each (arguments, units, axis order, sign).

## Coil fields (quasi-static)

Biot-Savart for a straight segment from **a** to **b** at point **p**, with
**r1 = a − p**, **r2 = b − p**:

B = μ0 I / (4π) · (r1 × r2)(|r1| + |r2|) / (|r1||r2|(|r1||r2| + r1·r2)).

Summing segments of a polyline approximates curved conductors; the error of an
n-gon circle falls roughly as 1/n². Analytic references: loop on axis
Bz = μ0 I R² / (2 (R² + z²)^{3/2}); Helmholtz pair (separation R) centre field
(4/5)^{3/2} μ0 N I / R; Maxwell pair (separation √3 R, opposed currents) gradient
3 μ0 N I R² h / (R² + h²)^{5/2} with h = √3 R / 2; finite solenoid centre field
μ0 n I (L/2) / √((L/2)² + R²); long wire μ0 I / (2π d). Quasi-static fields are
adequate for gradient and shim coils and for low-frequency RF estimates; at
Larmor wavelengths comparable to the body, use full-wave EM.

Gradient efficiency is the fitted dBz/dx per ampere in a stated region; linearity
is reported as deviation from the fitted (or centre) gradient, normalized either
pointwise or by G·r_max. Turner (1993) reviews coil design methods.

## Spherical-harmonic field description and shimming

Inside a source-free region, Bz satisfies Laplace's equation and can be expanded
in real solid harmonics (Romeo & Hoult 1984). The helpers use unnormalized
Cartesian forms up to 3rd order (z = bore axis), each divided by r0^l. A fitted
coefficient then has the unit of the map (Hz or T); the term reaches that value
where its polynomial / r0^l equals 1 (Z2 at (0, 0, r0), X2-Y2 at (r0, 0, 0)). On
the sphere r = r0 the largest value of a term is 1 for orders 0 and 1, Z2, X2-Y2,
Z3, X3 and Y3, 0.5 for ZX, ZY and XY, and 0.19 to 1.38 for the other third-order
terms, so a coefficient is not "the field at r0" of every term.

`shim_currents` solves a bounded linear least-squares problem with measured (or
modelled) per-unit-current field maps of each channel and returns the currents
that cancel the field: field + Σ c_i map_i + offset is minimized. The free
constant term is the centre-frequency adjustment. `weights` multiply the
residual, so the squared cost carries weights² (pass the magnitude image for
magnitude² weighting; `fieldmap_multiecho` squares its `magnitude` itself;
`fit_harmonics` is unweighted). Report residual standard deviation in the target
mask and channels at a limit.

## Field maps and the sign of the off-resonance phase

`fieldmap_multiecho` fits phase(TE) = phi0 + 2π f TE: a positive f (Hz) means
the image phase grows with echo time, i.e. the voxel signal is exp(+i 2π f TE).
An off-resonance correction that models exp(phase_sign · 2π i f t), as
`offres_least_squares` of `mri-reconstruction/scripts/mrfoundry_reconlib.py`
does, takes this map with `phase_sign=+1` when the echo images and the readout
data come from the same demodulated signal (same reader, no conjugation in
between). Phase images from another chain can have the other sign: find it on a
voxel of known offset. The closest echo pair (spacing d) fixes the unambiguous
range |f| < 1/(2d). With uneven echo times the other echoes can tell the aliases
f + k/d apart, which is what `max_abs_hz` switches on: an alias replaces the
value of the closest pair only if it raises the coherence of all echoes,
|Σ w exp(i(phase − 2π f TE))|, by more than 10 % of Σ w. With uniform or nearly
uniform spacing the aliases are equally coherent, the value of the closest pair
stays, and larger offsets need spatial unwrapping or a shorter spacing.

## RF energy, B1+rms and SAR

Flip angle θ = 2π γ̄ ∫B1(t) dt. For a pulse of duration τ and peak B1max,
∫B1 dt = B1max τ · (mean/peak of the shape). B1 in this formula is the rotating
component: a linearly polarized coil field of amplitude B holds B/2 of it. RF
energy per pulse ∝ ∫|B1|² dt; B1+rms over a window T is √(Σ∫|B1|² dt / T), so
one pulse given without its dead time needs the period:
`b1_rms(b1, dt, period_s=TR)` or `b1_rms_of_train`. For a given coil and body, SAR is
proportional to B1rms² and, in the quasi-static regime, approximately to B0²
(Collins & Wang 2011 discuss limits of this scaling).

IEC 60601-2-33 (edition 3.x) volume SAR limits, 6-min average: whole body 2 W/kg
(normal) / 4 W/kg (first level); head 3.2 W/kg; partial body 10 − 8·f (normal) or
10 − 6·f (first level) W/kg with f = exposed mass / patient mass; over any 10 s,
SAR must not exceed twice the stated limit. Local SAR (10 g, local RF transmit
coils): head and trunk 10 W/kg, extremities 20 W/kg (normal); 20, 20 and 40 W/kg
(first level). `iec_sar_limits` returns these; its numbers are the standard's
table as reproduced in Malik et al. 2015 (doi:10.1002/nbm.3256) and Tang &
Yamamoto 2023 (doi:10.2463/mrms.rev.2021-0047). A 6-min average of a scan shorter than
6 min depends on what precedes and follows it:
`time_averaged_sar(..., outside="zero")` or `outside="repeat"`. Confirm the edition and amendments in
force and any implant-specific conditions (often stated as a B1+rms limit). This
is research orientation, not a compliance assessment.

## Gradient switching and PNS

Slew rate dG/dt; dB/dt at radius r from isocentre ≈ slew · r for an ideal linear
gradient (actual coil fields extend and include concomitant components). The
effective stimulus duration t_s,eff of a monotonic segment is its peak-to-peak
change divided by its maximum rate of change. A hyperbolic strength-duration
model gives the threshold dB/dt = rb (1 + c / t_s,eff); IEC 60601-2-33 uses
rb = 20 T/s (E-field form 2.2 V/m) and c = 0.36 ms for whole-body gradients, with
normal-mode limit 80 % and first-level 100 % of this threshold. Measured
thresholds vary with coil and subject (den Boer et al. 2002); vendor models such
as SAFE predict coil-specific stimulation.

Two definitions are in use in this package, and both give the fraction of the
threshold as |ΔG| · r / (rb · (T + c)) for a gradient change ΔG (T/m) at distance
r (m) from isocentre:

| | duration T | segment | rheobase |
|---|---|---|---|
| IEC form (`effective_stimulus_duration`, `pns_threshold_dbdt`, `iec_dbdt_limit`) | t_s,eff = peak-to-peak change / maximum slew | monotonic run; a plateau does not end it | rb as dB/dt in T/s (20 T/s) |
| ramp form (`check_exported_seq.py --safety` of `pulse-sequence-design`) | the ramp duration that `check_exported_seq.py` reports (see its docstring) | see its docstring | rb / r as a slew rate in T/m/s (`--pns-rheobase`) |

They agree on one straight ramp. On any other ramp shape t_s,eff is shorter than
that ramp duration and the IEC fraction is larger (a sinusoid at 1 kHz: 1/(π f) = 0.318 ms
against 0.5 ms). State which definition a reported fraction uses, and convert the
rheobase: rheobase [T/m/s] = rheobase [T/s] / r [m].

## Noise, coil combination and SNR

Noise covariance Ψ = n nᴴ / N from noise-only samples; prewhitening with
W = L⁻¹ (Ψ = L Lᴴ), applied over the coil axis (`prewhiten`). Ψ = E[n nᴴ] is the
complex variance: Ψ_ii is twice the variance of one real component. Optimal
combination (Roemer et al. 1990) ρ = sᴴΨ⁻¹x / √(sᴴΨ⁻¹s) has noise of complex
variance 1, i.e. SD 1/√2 in the real part. "SNR units" (Kellman & McVeigh 2005)
means SD 1 in the real part, so that |ρ| is signal over the SD of one real noise
component: that is √2 · ρ, returned by `roemer_combine(..., snr_units=True)` and by
`snr_units_image` of `mri-reconstruction/scripts/mrfoundry_rawrecon.py`. The
default `roemer_combine` call returns ρ. SNR ∝ voxel volume · √(total sampling time),
with total sampling time ∝ averages × phase encodes / readout bandwidth per pixel;
the B0 dependence is ~B0 when sample noise dominates and steeper (~B0^{7/4}) when
coil noise dominates at low field (Hoult & Richards 1976).

Thermal noise of a resistance R at temperature T over the noise bandwidth B:
V_rms = √(4 k T R B) (`thermal_noise_vrms`; Johnson 1928, Nyquist 1928). Noise
figure of a chain of stages with gains G_i and noise factors F_i (Friis 1944):
F = F1 + (F2 − 1)/G1 + (F3 − 1)/(G1 G2) + … (`cascade_noise_figure`, in dB); a
loss of L dB before the first amplifier adds L dB.

## Sources

- IEC 60601-2-33: Medical electrical equipment — Particular requirements for the
  basic safety and essential performance of magnetic resonance equipment for
  medical diagnosis (ed. 3.2, 2015; check the current edition).
- Romeo F, Hoult DI. Magnet field profiling: analysis and correcting coil design.
  Magn Reson Med 1984;1:44–65.
- Turner R. Gradient coil design: a review of methods. Magn Reson Imaging
  1993;11:903–920.
- Roemer PB, Edelstein WA, Hayes CE, Souza SP, Mueller OM. The NMR phased array.
  Magn Reson Med 1990;16:192–225.
- Kellman P, McVeigh ER. Image reconstruction in SNR units: a general method for
  SNR measurement. Magn Reson Med 2005;54:1439–1447.
- Hoult DI, Richards RE. The signal-to-noise ratio of the nuclear magnetic
  resonance experiment. J Magn Reson 1976;24:71–85.
- Collins CM, Wang Z. Calculation of radiofrequency electromagnetic fields and
  their effects in MRI of human subjects. Magn Reson Med 2011;65:1470–1482.
- den Boer JA, Bourland JD, Nyenhuis JA, et al. Comparison of the threshold for
  peripheral nerve stimulation during gradient switching in whole body MR systems.
  J Magn Reson Imaging 2002;15:520–525.
- Johnson JB. Thermal agitation of electricity in conductors. Phys Rev
  1928;32:97–109. Nyquist H. Thermal agitation of electric charge in conductors.
  Phys Rev 1928;32:110–113.
- Friis HT. Noise figures of radio receivers. Proc IRE 1944;32:419–422.
