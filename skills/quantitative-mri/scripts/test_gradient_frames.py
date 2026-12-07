"""Frame tests (python test_gradient_frames.py): a forward phantom built from WORLD-frame gradients
must give a principal eigenvector along the known world direction after converting FSL bvecs, for
oblique affines with positive and negative determinants; skipping the FSL x-negation fails when
det > 0."""

import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _testkit import caught, raises, run_tests
from gradient_frames import (
    array_from_fsl,
    array_from_world,
    bvals_bvecs_from_vectors,
    fit_tensor_lls,
    fsl_from_world,
    read_fsl_bvecs,
    simulate_tensor_signal,
    tensor_scalars,
    world_from_array,
    world_from_fsl,
    world_from_lps,
)


def rot(a, b, c):
    ca, sa, cb, sb, cc, sc = np.cos(a), np.sin(a), np.cos(b), np.sin(b), np.cos(c), np.sin(c)
    Rx = np.array([[1, 0, 0], [0, ca, -sa], [0, sa, ca]])
    Ry = np.array([[cb, 0, sb], [0, 1, 0], [-sb, 0, cb]])
    Rz = np.array([[cc, -sc, 0], [sc, cc, 0], [0, 0, 1]])
    return Rz @ Ry @ Rx


def t_fsl_bvecs_in_oblique_frames():
    """FSL bvecs of an oblique affine with det > 0 and det < 0: the round trip to the world frame is exact and the
    principal eigenvector lies along the fiber of the phantom; bvecs used as array-frame vectors miss it when det > 0"""
    g = np.random.default_rng(0).normal(size=(30, 3))
    g /= np.linalg.norm(g, axis=1, keepdims=True)
    g_world = np.vstack([np.zeros((2, 3)), g, g])
    bvals = np.r_[0, 0, np.full(30, 1000.0), np.full(30, 2000.0)]
    fiber = np.array([1.0, 0.3, -0.2])
    fiber /= np.linalg.norm(fiber)
    D = 1.7e-3 * np.outer(fiber, fiber) + 0.3e-3 * (np.eye(3) - np.outer(fiber, fiber))
    S = simulate_tensor_signal(D, g_world, bvals)
    found = []
    for sign in (+1, -1):
        A = np.eye(4)
        A[:3, :3] = rot(0.3, -0.2, 0.5) @ np.diag([2.0 * sign, 2.0, 2.5])
        assert np.sign(np.linalg.det(A[:3, :3])) == sign
        bvec = fsl_from_world(g_world, A)
        assert np.allclose(world_from_fsl(bvec, A), g_world)
        _, ev, v1 = fit_tensor_lls(S, bvals, array_from_fsl(bvec, A))
        v1w = world_from_array(v1[None], A)[0]
        assert abs(abs(v1w @ fiber) - 1) < 1e-8, (sign, v1w)
        _, _, v_wrong = fit_tensor_lls(S, bvals, bvec)
        wrong = abs(world_from_array(v_wrong[None], A)[0] @ fiber)
        if sign > 0:
            assert wrong < 0.99, wrong
        found.append(
            "det %+d: FSL round trip ok; eigenvector in world frame matches the phantom; using FSL bvecs as array frame gives |cos| %.3f"
            % (sign, wrong)
        )
    return "; ".join(found)


def t_vendor_vectors():
    """vendor vectors in LPS with b encoded in the squared norm: b from the squared norm, LPS -> RAS world"""
    vec = np.array([[0, 0, 0], [0.6, 0, 0.8], [0, -(0.5**0.5), 0]])
    b, u = bvals_bvecs_from_vectors(vec, 2000.0)
    assert (
        np.allclose(b, [0, 2000, 1000])
        and np.allclose(np.linalg.norm(u[1:], axis=1), 1)
        and np.allclose(u[0], 0)
    )
    assert np.allclose(world_from_lps([1.0, 2.0, 3.0]), [-1.0, -2.0, 3.0])


# ---- Tensor scalars, file layouts, vectors that are not unit, rank, missing b = 0, weighting, non-positive voxels.
# ---- Truth is the tensor written out below; signals come from S0 exp(-b g^T D g) typed here, not from the helpers.
def _dirs(n, seed):
    v = np.random.default_rng(seed).normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


EV = np.array([1.5e-3, 0.5e-3, 0.25e-3])  # eigenvalues, mm2/s
E1 = np.array([0.6, -0.64, 0.48])
E2 = np.cross(E1, [0, 0, 1.0])
E2 /= np.linalg.norm(E2)
E3 = np.cross(E1, E2)
DT = EV[0] * np.outer(E1, E1) + EV[1] * np.outer(E2, E2) + EV[2] * np.outer(E3, E3)
# 0.7071 for these eigenvalues
FA_TRUE = np.sqrt(1.5 * ((EV - EV.mean()) ** 2).sum() / (EV**2).sum())


def _signal(gg, bb, s0=1.0):
    return s0 * np.exp(-bb * np.einsum("ni,ij,nj->n", gg, DT, gg))


def t_tensor_scalars():
    """tensor_scalars: eigenvalues (3, 2, 1) in arbitrary units give FA 0.4629, MD 2, AD 3, RD 1.5; FA 0 isotropic, 1 for one eigenvalue; um2/ms; shapes kept"""
    fa, md, ad, rd = tensor_scalars([3.0, 2.0, 1.0], units="mm2/s")
    assert (
        abs(fa - np.sqrt(1.5 * 2.0 / 14.0)) < 1e-12
        and abs(fa - 0.4629) < 1e-4
        and abs(md - 2.0) < 1e-12
        and abs(ad - 3.0) < 1e-12
        and abs(rd - 1.5) < 1e-12
    )
    assert (
        abs(tensor_scalars([5.0, 5.0, 5.0])[0]) < 1e-12
        and abs(tensor_scalars([4.0, 0.0, 0.0])[0] - 1) < 1e-12
    )
    # any order; diffusivities x 1000
    fa2, md2, ad2, rd2 = tensor_scalars([1.0, 3.0, 2.0], units="um2/ms")
    assert (
        abs(fa2 - fa) < 1e-12
        and abs(md2 - 2000.0) < 1e-9
        and abs(ad2 - 3000.0) < 1e-9
        and abs(rd2 - 1500.0) < 1e-9
    )
    out = tensor_scalars(np.tile(EV, (4, 5, 1)))
    assert (
        all(o.shape == (4, 5) for o in out)
        and np.allclose(out[0], FA_TRUE)
        and np.allclose(out[1], EV.mean())
    )
    assert tensor_scalars(np.zeros(3))[0] == 0 and np.isnan(tensor_scalars([np.nan] * 3)[0])
    assert raises(lambda: tensor_scalars(EV, units="m2/s"), "units")


def t_bvec_file_layout():
    """the 3 x n layout of a .bvec file gives the same vectors as (n, 3) in every converter; a 3 x 3 file is read as FSL rows"""
    A = np.diag([2.0, 2.0, 2.5, 1.0])
    gg = _dirs(12, 3)
    assert np.allclose(array_from_fsl(gg.T, A), array_from_fsl(gg, A)) and np.allclose(
        world_from_fsl(gg.T, A), world_from_fsl(gg, A)
    ), (
        "a (3, n) table gives other vectors than the same table as (n, 3): largest difference %.3f"
        % np.abs(array_from_fsl(gg.T, A) - array_from_fsl(gg, A)).max()
    )
    assert np.allclose(array_from_world(gg.T, A), array_from_world(gg, A)) and np.allclose(
        world_from_lps(gg.T), world_from_lps(gg)
    )
    assert np.allclose(bvals_bvecs_from_vectors(0.5 * gg.T, 1000.0)[0], 250.0)
    assert raises(lambda: array_from_fsl(np.ones((4, 6)), A), "(n, 3)")
    D1, w1, v1 = fit_tensor_lls(
        _signal(np.vstack([np.zeros((1, 3)), gg]), np.r_[0.0, np.full(12, 1000.0)]),
        np.r_[0.0, np.full(12, 1000.0)],
        np.vstack([np.zeros((1, 3)), gg]).T,
    )
    assert np.allclose(w1, EV, rtol=1e-8)
    with tempfile.TemporaryDirectory() as d:
        np.savetxt(d + "/three.bvec", gg[:3].T)
        np.savetxt(d + "/rows.bvec", gg.T)
        np.savetxt(d + "/cols.bvec", gg)
        assert np.allclose(read_fsl_bvecs(d + "/three.bvec"), gg[:3])
        assert np.allclose(read_fsl_bvecs(d + "/rows.bvec"), gg) and np.allclose(
            read_fsl_bvecs(d + "/cols.bvec"), gg
        )


def t_non_unit_vectors_warn():
    """vectors whose norm encodes b, passed with the true b-values, give a warning that names bvals_bvecs_from_vectors"""
    gg = np.vstack([np.zeros((1, 3)), _dirs(15, 4), _dirs(15, 5)])
    bb = np.r_[0.0, np.full(15, 1000.0), np.full(15, 2000.0)]
    S = _signal(gg, bb)
    scaled = gg * np.sqrt(bb / bb.max())[:, None]
    (_, w_bad, _), msgs = caught(lambda: fit_tensor_lls(S, bb, scaled))
    assert any("bvals_bvecs_from_vectors" in m for m in msgs), msgs
    assert abs(w_bad.mean() / EV.mean() - 1) > 0.05  # the result is wrong, hence the warning
    b2, u2 = bvals_bvecs_from_vectors(scaled, 2000.0)
    (_, w_ok, _), msgs = caught(lambda: fit_tensor_lls(S, b2, u2))
    assert np.allclose(w_ok, EV, rtol=1e-8) and not msgs, msgs
    # rounded vectors of a vendor file stay silent
    assert not caught(lambda: fit_tensor_lls(S, bb, np.round(gg, 3)))[1]
    assert any("unit" in m for m in caught(lambda: simulate_tensor_signal(DT, scaled, bb))[1])


def t_underdetermined_fit_raises():
    """four directions, one shell without b = 0, or b-values under b0_threshold raise ValueError with the cause"""
    g4 = np.vstack([np.zeros((1, 3)), _dirs(4, 6)])
    b4 = np.r_[0.0, np.full(4, 1000.0)]
    assert raises(lambda: fit_tensor_lls(_signal(g4, b4), b4, g4), "rank 4"), (
        "four directions cannot determine six tensor elements: the fit must raise and name the rank"
    )
    g30 = _dirs(30, 7)
    b30 = np.full(30, 1000.0)
    assert raises(lambda: fit_tensor_lls(_signal(g30, b30), b30, g30), "second shell")
    gg = np.vstack([np.zeros((1, 3)), g30])
    bb = np.r_[0.0, b30]
    # b in ms/um2 with the default threshold
    assert raises(lambda: fit_tensor_lls(_signal(gg, bb), bb / 1e3, gg), "b0_threshold")
    _, w, _ = fit_tensor_lls(_signal(gg, bb), bb / 1e3, gg, b0_threshold=0.05)
    assert np.allclose(w, EV * 1e3, rtol=1e-8)  # um2/ms
    assert raises(
        lambda: fit_tensor_lls(np.tile(_signal(gg, bb)[:, None, None], (1, 4, 5)), bb, gg), "LAST"
    )


def t_fit_without_b0_volume():
    """two shells without a b = 0 volume: S0 is fitted and the tensor comes back exactly"""
    gg = np.vstack([_dirs(10, 8), _dirs(12, 9)])
    bb = np.r_[np.full(10, 250.0), np.full(12, 1500.0)]
    D, w, v1 = fit_tensor_lls(_signal(gg, bb, s0=60.0), bb, gg)
    assert (
        np.allclose(w, EV, rtol=1e-8)
        and abs(abs(v1 @ E1) - 1) < 1e-8
        and np.allclose(D, DT, atol=1e-11)
    )


def t_weighted_fit_with_low_shell():
    """b 200 next to b 1000, SNR 30: weighted=True gives SD(MD) below 4 % and MD within 1 %; the default spread is above 8 %"""
    rng = np.random.default_rng(10)
    gg = np.vstack([np.zeros((1, 3)), _dirs(30, 11), _dirs(30, 12)])
    bb = np.r_[0.0, np.full(30, 200.0), np.full(30, 1000.0)]
    noisy = np.abs(
        _signal(gg, bb)[None]
        + (1 / 30.0) * (rng.normal(size=(2000, 61)) + 1j * rng.normal(size=(2000, 61)))
    )
    md_w = fit_tensor_lls(noisy, bb, gg, weighted=True)[1].mean(1)
    md_d = fit_tensor_lls(noisy, bb, gg)[1].mean(1)
    assert np.std(md_w) / EV.mean() < 0.04 and abs(md_w.mean() / EV.mean() - 1) < 0.01, (
        np.std(md_w) / EV.mean(),
        md_w.mean() / EV.mean() - 1,
    )
    assert np.std(md_d) / EV.mean() > 0.08
    D, w, v1 = fit_tensor_lls(_signal(gg, bb, s0=50.0), bb, gg, weighted=True)  # noiseless: exact
    assert np.allclose(w, EV, rtol=1e-8) and abs(abs(v1 @ E1) - 1) < 1e-8


def t_non_positive_voxels_are_nan():
    """voxels with a zero or negative sample return NaN with one warning that counts them; the other voxels are fitted as before"""
    gg = np.vstack([np.zeros((2, 3)), _dirs(20, 13)])
    bb = np.r_[0.0, 0.0, np.full(20, 1000.0)]
    S = np.tile(120.0 * _signal(gg, bb), (6, 1))
    S[1] = 0.0
    S[4, 7] = 0.0
    S[5, 9] = -3.0
    (D, w, v1), msgs = caught(lambda: fit_tensor_lls(S.reshape(2, 3, -1), bb, gg))
    bad = np.array([[False, True, False], [False, True, True]])
    assert (
        D.shape == (2, 3, 3, 3)
        and np.isnan(w[bad]).all()
        and np.isnan(D[bad]).all()
        and np.isnan(v1[bad]).all()
    )
    assert np.allclose(w[~bad], EV, rtol=1e-8) and any("3 of 6" in m for m in msgs), msgs
    (_, ww, _), msgs = caught(lambda: fit_tensor_lls(S, bb, gg, weighted=True))
    assert (
        np.isnan(ww[bad.ravel()]).all()
        and np.allclose(ww[~bad.ravel()], EV, rtol=1e-8)
        and any("3 of 6" in m for m in msgs)
    )


if __name__ == "__main__":
    run_tests(
        [
            t_fsl_bvecs_in_oblique_frames,
            t_vendor_vectors,
            t_tensor_scalars,
            t_bvec_file_layout,
            t_non_unit_vectors_warn,
            t_underdetermined_fit_raises,
            t_fit_without_b0_volume,
            t_weighted_fit_with_low_shell,
            t_non_positive_voxels_are_nan,
        ],
        "all gradient-frame tests passed",
    )
