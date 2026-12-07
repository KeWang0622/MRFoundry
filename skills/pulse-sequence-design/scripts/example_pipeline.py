#!/usr/bin/env python3
"""Complete, tested simulation-study pipeline to ADAPT (python example_pipeline.py --out demo [--backend julia]).

  build the sequence and its spec -> check the read-back file against the spec -> waveform figure -> KomaMRI Bloch
  simulation of the exported file -> measurement archive with provenance hashes -> standalone reconstruction from the
  archive alone -> orientation/value check against the known object -> replay check -> report with MEASURED parameters.

Swap in your own builder (spoiled GRE here; python mrfoundry_seqlib.py build --list names the others), object,
expectations and fit (../../quantitative-mri/scripts/qmri_fit.py). Keep reconstruct() importable/standalone: it reads
only the archive, so it can be rerun on new data. Needs pypulseq, numpy, matplotlib and KomaMRI (komamripy, or
--backend julia after setup_koma_julia.sh; python mrfoundry_seqlib.py --sim-status says which is ready).

What this example does NOT test: the object lies at z = 0 and every spin is a point, so slice selection, the slice
rephaser, spoilers and crushers have no effect on the simulated signal. The checker's items on the exported file
(slice width, through-slice signal, spoiler and crusher moments) test them; for a simulation that shows them, repeat
the object through the slice with mrfoundry_seqlib.through_slice (n times the cost).
"""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")
os.environ.setdefault("JULIA_NUM_THREADS", "4")
from mrfoundry_seqlib import (  # noqa: E402
    cartesian_gre,
    export,
    simulate_with_koma,
    kspace_grid,
    plot_waveforms,
    replay_check,
)
from check_exported_seq import measure  # noqa: E402


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def reconstruct(archive, output):
    """Standalone: uses only the measurement archive (copy this function into reconstruct.py)."""
    d = np.load(archive)
    n = tuple(int(v) for v in d["matrix"])
    # [ky, kx] from the exported k
    grid = kspace_grid(d["raw_signal"], d["k_cycles_per_m"], float(d["fov_m"]), n)[0]
    img = np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(grid)))  # [y, x], index n//2 is r = 0
    np.savez(output, image=img, input_sha256=np.array(sha256(archive)))
    return img


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="demo")
    ap.add_argument(
        "--backend",
        default="komamripy",
        choices=("komamripy", "julia"),
        help="simulate_with_koma backend",
    )
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(exist_ok=True)
    n, fov = 32, 0.2
    built, info = cartesian_gre(
        nx=n, fov_m=fov, te_s=6e-3, tr_s=20e-3, flip_deg=15, slice_thickness_m=5e-3
    )
    seq, spec_file = export(built, info, out / "sequence.seq")  # sequence.seq + sequence.spec.json
    # the read-back file against its spec
    rep, checks = measure(seq, **json.loads(Path(spec_file).read_text()))
    bad = [c for c in checks if not c["pass"]]
    assert not bad, bad  # stop before simulating a wrong sequence
    plot_waveforms(seq, out / "waveforms.png", t_window=(0, 3 * info["tr_s"]))
    yy, xx = np.mgrid[0:n, 0:n]
    rho = ((xx - 12) ** 2 + (yy - 18) ** 2 <= 36) * 1.0 + (
        (xx - 22) ** 2 + (yy - 10) ** 2 <= 9
    ) * 0.5
    x = (xx - n // 2) * fov / n
    y = (yy - n // 2) * fov / n  # object index n//2 at r = 0, [y, x]
    np.savez(out / "object.npz", x=x, y=y, rho=rho)
    # x, y, z (m), rho, T1, T2 (s)
    spins = (x, y, np.zeros_like(x), rho, np.full(rho.shape, 0.3), np.full(rho.shape, 0.005))
    sim = simulate_with_koma(seq, *spins, backend=a.backend)
    np.savez(
        out / "simulation.npz",
        raw_signal=sim["samples"],
        k_cycles_per_m=sim["k"],
        adc_times_s=sim["t"],
        fov_m=fov,
        matrix=np.array([n, n]),
        sequence_sha256=np.array(sha256(seq)),
        object_sha256=np.array(sha256(out / "object.npz")),
    )
    # deliver the samples exactly as simulated (no conjugation, rescaling or reordering); before finishing, replay the
    # DELIVERED file from scratch and compare with the DELIVERED archive, as anyone who simulates the .seq again would
    arch = np.load(out / "simulation.npz")
    assert str(arch["sequence_sha256"]) == sha256(seq), "archive is not from this .seq"
    replay = replay_check(seq, arch["raw_signal"], *spins, backend=a.backend)
    img = reconstruct(out / "simulation.npz", out / "recon.npz")
    corr = float(np.corrcoef(abs(img).ravel(), rho.ravel())[0, 1])
    assert corr > 0.98, f"orientation/centring mismatch: corr {corr:.3f}"
    report = {
        "measured_from_export": {
            k: rep[k]
            for k in (
                "te_ms",
                "tr_ms",
                "excitation_flip_deg",
                "excitation_slice_fwhm_mm",
                "excitations_before_first_adc",
            )
        },
        "realized_by_builder": {
            k: info[k] for k in ("te_s", "tr_s", "slice_fwhm_m", "duration_s", "n_adc")
        },
        "checks": {c["item"]: c["pass"] for c in checks},
        "not_checked": rep.get("not_checked", []),
        "bloch_simulator": "KomaMRI via " + a.backend,
        "image_object_correlation": corr,
        "replay_relative_difference": replay,
        "not_tested_by_this_object": "slice selection, rephasing, spoiling and crushers (object at z = 0): see the checks on the export",
    }
    (out / "report.json").write_text(json.dumps(report, indent=1))
    print(json.dumps(report))
    return 0


if __name__ == "__main__":
    sys.exit(main())
