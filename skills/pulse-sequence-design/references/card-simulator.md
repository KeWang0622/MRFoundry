# Card: KomaMRI simulation of the exported file

    S=.agents/skills/pulse-sequence-design/scripts
    sh $S/setup_koma_julia.sh > koma.log 2>&1 &        # once, from the workspace root, first thing: 5-15 min
    python $S/mrfoundry_seqlib.py --sim-status         # under 2 s, reads files only, never starts Julia

**Install.** `setup_koma_julia.sh [DIR]` puts Julia 1.10, KomaMRICore and KomaMRIFiles into `./koma_julia`
(`--dry-run` prints the download and writes nothing). It writes `./koma_status.json` (stage, pid, start, end,
error, julia, project, depot, log, versions) and logs to `koma_julia/setup.log`. A second start while one runs
exits 3 and prints how long the first has been running: wait for it. `--sim-status`, run in the folder where the
install was started, prints `simulator: ready` with the Julia binary, the project and the call,
`installing since N s` with the last log line, `failed after N s` with the failing step and the command to start
again, or `not started`; then whether komamripy can be imported. Never search the disk for Julia.

**Backends** of `simulate_with_koma`, same signal from both:
- `backend='julia'`: the install above; paths from `MRFOUNDRY_JULIA` and `MRFOUNDRY_KOMA_PROJECT`, else from
  `./koma_status.json` (call it from that folder), or pass `julia=` and `julia_project=`.
- `backend='komamripy'` (default): `pip install komamripy`; its first call installs its own Julia and KomaMRI
  (several minutes). Do not run both installs at once.

**While it installs**, design checks (steady state, signal nulls, slice-axis dephasing) may use any quick
simulation of your own. The delivered signal must be KomaMRI output of the delivered file: output of MRzero, EPG,
own Bloch code or ideal-signal formulas differs from a KomaMRI replay in scale, sign and timing conventions.

**Simulate** (x, y, z in m; T1, T2 in s; one entry per spin; optional `T2s`, `B0_Hz`):

    out = simulate_with_koma('file.seq', x, y, z, rho, T1, T2, backend='julia')
    out['samples']   # complex (n_adc, n_samples), chronological;  out['k'] (n_adc, n_samples, 3) cycles/m;  out['t'] s

It prints `KomaMRI (julia): N spins x M ADC samples in K ADC events` before the run (with an estimate from the
last run in this folder) and `KomaMRI: done in T s` after: try a small matrix first. Samples are
sum(rho exp(-2 pi i k.r)) with pypulseq's k: save them as returned, never conjugated, rescaled or reordered, and
reconstruct with exp(+2 pi i k.r). `kspace_grid(samples, k, fov_m, n)` with `n = (ny, nx)` returns
`grid[group, ky, kx]` from the exported k (`drop_off_grid=True` for oversampled lines); the image is
`fftshift(ifft2(ifftshift(grid)))`, index n//2 at r = 0. `plot_waveforms(seq_file, png)` needs matplotlib.

**Replay check** (the last step before delivering):

    replay_check('file.seq', delivered_samples, x, y, z, rho, T1, T2, backend='julia')

simulates the file again and prints `PASS replay check: ...` or a FAIL line; above `tol=0.01` it raises
AssertionError. `post=` takes a function for a weighting your pipeline applies after the simulation. A signal
combined from several simulations: simulate each part again, combine, compare with
`relative_difference_up_to_phase(a, b)`.

**What the replay does not test: the sequence.** Each spin is a point, so an object at z = 0 gives the same
signal with a wrong slice width, a missing rephaser, spoiler or crusher. The checker tests those on the export
(slice FWHM, through-slice signal, spoiler and crusher moments). For a simulation that shows them,
`through_slice(x, y, rho, thickness_m, n, T1, T2)` returns `(x, y, z, rho, T1, T2)` with the object repeated at
n positions through the slice (density / n, n times the cost; n above the largest gradient moment across the
thickness in cycles). A spoiler cannot dephase point spins inside a voxel: give a test object T2 << TR, or use
`through_slice`.

End-to-end example: `python $S/example_pipeline.py --out demo --backend julia`.
