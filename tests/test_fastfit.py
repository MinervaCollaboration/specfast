"""Optics wavelength, node-varying Gauss-Hermite LSF, serial CTI, and the
semi-analytic block fitter (specfast.doppler.fastfit)."""

import numpy as np
import pytest
from synth import LAM0, LSF_SIGMA_MPS, NPIX, line_spectrum, make_scene

from specfast.conventions import C_KMS
from specfast.doppler import ExposureContext, ForwardModel, Telluric
from specfast.doppler.fastfit import (
    fit_block_fast,
    model_and_jacobian,
    project_block,
    schur_terms,
)
from specfast.doppler.grid import gh_kernel, kernel_sigma_mps
from specfast.doppler.library import GaussHermiteLSF, OpticsWavelength, SerialCTI


def _rich_model(cti=False, illumination="gh", sampling="average", trend=False, along=False):
    """The synth scene with the optics wavelength, a GH LSF varying along the
    order with an illumination kernel, a telluric component and optional CTI."""
    cfree = illumination == "hermite_cf"
    if cfree:
        illumination = "hermite"
    sc = make_scene(seed=3)
    m0 = sc.model
    grid = m0.grid
    rng = np.random.default_rng(5)
    t_ln = grid.lnlam
    tau_w = line_spectrum(t_ln, rng.uniform(t_ln[0], t_ln[-1], 20), rng.uniform(0, 0.3, 20), 2.0)
    tell = Telluric(lnlam=t_ln, tau_dry=np.zeros_like(t_ln), tau_water=tau_w)
    disp = LAM0 * 1.3 / C_KMS
    half = 0.5 * (NPIX - 1)
    dist = 0.1 * np.sin(np.arange(NPIX) / 120.0)
    wave = OpticsWavelength(
        degree=2,
        x_center=half,
        x_scale=half,
        base=np.array([LAM0, disp * half, -0.3]),
        base_center=half,
        base_scale=half,
        distortion=dist,
    )
    basis = None
    if illumination == "basis":
        u = np.arange(-21, 22) * 250.0
        b1 = np.exp(-0.5 * (u / 1200) ** 2)
        b1 = b1 / b1.sum() - np.exp(-0.5 * (u / 1600) ** 2) / np.exp(-0.5 * (u / 1600) ** 2).sum()
        basis = np.array([b1 * 0.05, np.gradient(b1) * 0.05])
    lsf = GaussHermiteLSF.for_grid(
        grid,
        LSF_SIGMA_MPS * 1.3,
        pixel_lo=0.0,
        pixel_hi=NPIX - 1.0,
        illumination=illumination,
        basis=basis,
        basis_step_mps=250.0 if basis is not None else None,
        hermite_orders=(3, 6) if illumination == "slit" else (2, 6),
        illum_trend=trend,
        illum_along=along,
        illum_along_degree=2 if cfree else 1,
        illum_centroid_free=cfree,
        gauss_offsets=(-1.5, -0.5, 0.5, 1.5),
        x_lambda=0.4,
    )
    model = ForwardModel(
        wavelength=wave,
        continuum=m0.continuum,
        lsf=lsf,
        factors=(*m0.factors, tell),
        grid=grid,
        pixels=m0.pixels,
        cti=SerialCTI() if cti else None,
        sampling=sampling,
    )
    p = sc.params()
    p["wavelength"] = {"coeffs": np.array([0.01, 0.0, 0.0])}
    p["lsf"] = {
        "map": np.array([LSF_SIGMA_MPS, 0.05, 0.02, 0.01, 0.005, -0.02]),
        "illum": np.zeros(lsf.n_illum),
    }
    p["telluric"] = {"water": np.array([1.0])}
    if cti:
        p["cti"] = SerialCTI.kiwispec_default()
        p["cti"]["signal_scale"] = np.array([1.0])
    return model, p


def test_gh_kernel_reduces_to_gaussian_and_red_tail():
    k = gh_kernel(1500.0, 0.0, 0.0, 250.0, 40)
    assert abs(kernel_sigma_mps(k, 250.0) - 1500.0) < 5.0
    kr = gh_kernel(1500.0, 0.05, 0.0, 250.0, 40)
    u = np.arange(-40, 41) * 250.0
    assert np.sum(u * kr) > 0  # positive h3 = red tail


def test_hermite_illumination_zero_is_static_and_h3_matches_gh_kernel():
    """hermite coefficients are h_n in the gh_kernel convention: zero leaves
    the static kernel, and h_3 alone reproduces gh_kernel's h3 (to the
    renormalization)."""
    grid = make_scene(seed=3).model.grid
    lsf = GaussHermiteLSF.for_grid(
        grid,
        2000.0,
        pixel_lo=0.0,
        pixel_hi=1.0,
        nnode=1,
        illumination="hermite",
        hermite_orders=(2, 5),
    )
    assert lsf.n_illum == 4
    m = np.array([1500.0, 0, 0, 0, 0, 0])
    k0 = lsf.kernels({"map": m, "illum": np.zeros(4)}, grid)[0]
    assert np.allclose(k0, gh_kernel(1500.0, 0, 0, grid.step_mps, lsf.half_width))
    k3 = lsf.kernels({"map": m, "illum": np.array([0, 0.03, 0, 0])}, grid)[0]
    # gh_kernel clips a small negative lobe; this kernel keeps it
    assert np.allclose(k3, gh_kernel(1500.0, 0.03, 0, grid.step_mps, lsf.half_width), atol=1e-4)
    # even orders keep the kernel symmetric; the width term h_2 widens it
    k2 = lsf.kernels({"map": m, "illum": np.array([0.05, 0, 0, 0])}, grid)[0]
    assert np.allclose(k2, k2[::-1])
    assert kernel_sigma_mps(k2, grid.step_mps) > kernel_sigma_mps(k0, grid.step_mps)


def test_illumination_trend_applies_linear_wavelength_dependence():
    grid = make_scene(seed=3).model.grid
    kw = dict(pixel_lo=0.0, pixel_hi=1.0, nnode=1, illumination="hermite", hermite_orders=(2, 3))
    lt = GaussHermiteLSF.for_grid(grid, 2000.0, illum_trend=True, x_lambda=0.5, **kw)
    lf = GaussHermiteLSF.for_grid(grid, 2000.0, **kw)
    assert lt.n_illum == 4 and lf.n_illum == 2
    m = np.array([1500.0, 0, 0, 0, 0, 0])
    kt = lt.kernels({"map": m, "illum": np.array([0.01, 0.02, 0.04, -0.02])}, grid)[0]
    kf = lf.kernels({"map": m, "illum": np.array([0.03, 0.01])}, grid)[0]
    assert np.allclose(kt, kf)


def test_gaussians_perturbation_keeps_flux_and_centroid():
    grid = make_scene(seed=3).model.grid
    lsf = GaussHermiteLSF.for_grid(
        grid, 2000.0, pixel_lo=0.0, pixel_hi=1.0, nnode=1, illumination="gaussians"
    )
    assert lsf.n_illum == 11
    m = np.array([1500.0, 0, 0, 0, 0, 0])
    k0 = lsf.kernels({"map": m, "illum": np.zeros(11)}, grid)[0]
    a = np.zeros(11)
    a[8] = 0.3  # move 30% of the flux to +1.5 sigma: a red shoulder
    k = lsf.kernels({"map": m, "illum": a}, grid)[0]
    u = np.arange(-lsf.half_width, lsf.half_width + 1)
    assert abs(np.sum(u * k)) < 1e-9 and abs(np.sum(u * k0)) < 1e-9
    assert np.sum(u**3 * k) > 0
    assert k.sum() == pytest.approx(1.0)


def test_illumination_along_order_varies_between_nodes():
    grid = make_scene(seed=3).model.grid
    kw = dict(pixel_lo=0.0, pixel_hi=1.0, nnode=3, illumination="hermite", hermite_orders=(2, 3))
    la = GaussHermiteLSF.for_grid(grid, 2000.0, illum_along=True, **kw)
    lf = GaussHermiteLSF.for_grid(grid, 2000.0, **kw)
    assert la.n_illum == 4
    m = np.array([1500.0, 0, 0, 0, 0, 0])
    ka = la.kernels({"map": m, "illum": np.array([0.02, 0.01, 0.04, -0.02])}, grid)
    # nodes u = -1/2, 0, +1/2: coefficients c + c_u u
    for k, u in zip(ka, (-0.5, 0.0, 0.5), strict=True):
        c = np.array([0.02 + 0.04 * u, 0.01 - 0.02 * u])
        kf = lf.kernels({"map": m, "illum": c}, grid)[1]
        assert np.allclose(k, kf)


def test_hermite_centroid_free_keeps_centroid_and_shape():
    grid = make_scene(seed=3).model.grid
    kw = dict(pixel_lo=0.0, pixel_hi=1.0, nnode=1, illumination="hermite", hermite_orders=(2, 5))
    lf = GaussHermiteLSF.for_grid(grid, 2000.0, illum_centroid_free=True, **kw)
    lp = GaussHermiteLSF.for_grid(grid, 2000.0, **kw)
    m = np.array([2000.0, 0, 0, 0, 0, 0])
    k0 = lf.kernels({"map": m, "illum": np.zeros(4)}, grid)[0]
    u = np.arange(k0.size) - k0.size // 2
    il = np.array([0.0, 0.03, 0.0, 0.02])
    kf = lf.kernels({"map": m, "illum": il}, grid)[0]
    kp = lp.kernels({"map": m, "illum": il}, grid)[0]
    assert abs(np.sum(u * kp) - np.sum(u * k0)) > 1e-3
    assert np.sum(u * kf) == pytest.approx(np.sum(u * k0), abs=1e-9)
    # the skewness (third central moment) survives
    assert abs(np.sum(u**3 * kf) - np.sum(u**3 * k0)) > 1e-3
    # even terms are unchanged
    ie = np.array([0.03, 0.0, 0.02, 0.0])
    assert np.allclose(
        lf.kernels({"map": m, "illum": ie}, grid)[0], lp.kernels({"map": m, "illum": ie}, grid)[0]
    )


def test_illumination_along_order_quadratic():
    grid = make_scene(seed=3).model.grid
    kw = dict(pixel_lo=0.0, pixel_hi=1.0, nnode=3, illumination="hermite", hermite_orders=(2, 3))
    la = GaussHermiteLSF.for_grid(grid, 2000.0, illum_along=True, illum_along_degree=2, **kw)
    lf = GaussHermiteLSF.for_grid(grid, 2000.0, **kw)
    assert la.n_illum == 6
    m = np.array([1500.0, 0, 0, 0, 0, 0])
    il = np.array([0.02, 0.01, 0.04, -0.02, 0.08, 0.03])
    ka = la.kernels({"map": m, "illum": il}, grid)
    for k, u in zip(ka, (-0.5, 0.0, 0.5), strict=True):
        c = il[:2] + il[2:4] * u + il[4:] * u**2
        kf = lf.kernels({"map": m, "illum": c}, grid)[1]
        assert np.allclose(k, kf)


def test_slit_illumination_is_static_at_zero_and_convolves():
    grid = make_scene(seed=3).model.grid
    lsf = GaussHermiteLSF.for_grid(
        grid,
        2000.0,
        pixel_lo=0.0,
        pixel_hi=1.0,
        nnode=1,
        illumination="slit",
        hermite_orders=(3, 6),
    )
    assert lsf.n_illum == 5
    m = np.array([1500.0, 0, 0, 0, 0, 0])
    k0 = lsf.kernels({"map": m, "illum": np.zeros(5)}, grid)[0]
    ks = gh_kernel(1500.0, 0, 0, grid.step_mps, lsf.half_width)
    assert np.allclose(k0, ks, atol=1e-6)
    # a wider slit image widens the kernel; a skewed one gives a red tail
    kw = lsf.kernels({"map": m, "illum": np.array([0.2, 0, 0, 0, 0])}, grid)[0]
    assert kernel_sigma_mps(kw, grid.step_mps) > kernel_sigma_mps(k0, grid.step_mps)
    kr = lsf.kernels({"map": m, "illum": np.array([0, 0.1, 0, 0, 0])}, grid)[0]
    u = np.arange(-lsf.half_width, lsf.half_width + 1)
    mu = np.sum(u * kr)
    assert np.sum((u - mu) ** 3 * kr) > 0


def test_hermite_orders_validated():
    grid = make_scene(seed=3).model.grid
    with pytest.raises(ValueError, match="hermite_orders"):
        GaussHermiteLSF.for_grid(
            grid, 2000.0, pixel_lo=0.0, pixel_hi=1.0, illumination="hermite", hermite_orders=(1, 4)
        )


def test_optics_wavelength_plain_quadratic_without_base():
    w = OpticsWavelength(degree=2, x_center=100.0, x_scale=100.0)
    x = np.array([0.0, 100.0, 200.0])
    lam = w.evaluate({"coeffs": np.array([5000.0, 10.0, 1.0])}, x, ExposureContext())
    assert np.allclose(lam, [5000 - 10 + 1, 5000, 5000 + 10 + 1])


def test_optics_wavelength_distortion_moves_pixels():
    d = np.full(300, 0.5)
    w = OpticsWavelength(degree=1, x_center=0.0, x_scale=1.0, distortion=d)
    lam = w.evaluate({"coeffs": np.array([0.0, 1.0])}, np.array([10.0]), ExposureContext())
    assert lam[0] == pytest.approx(10.5)


def test_node_lsf_constant_map_matches_single_kernel():
    model, p = _rich_model()
    p["lsf"]["map"] = np.array([LSF_SIGMA_MPS, 0, 0, 0, 0, 0])
    ks, w = model.node_kernels(p, ExposureContext())
    assert len(ks) == 5 and w.shape == (5, NPIX)
    assert np.allclose(w.sum(axis=0), 1.0)
    for k in ks:
        assert np.allclose(k, ks[0])


@pytest.mark.parametrize("cti", [False, True])
@pytest.mark.parametrize(
    "illumination,trend,along",
    [
        ("gh", False, False),
        ("gh", False, True),
        ("basis", False, False),
        ("hermite", False, False),
        ("hermite", True, True),
        ("hermite_cf", False, True),
        ("gaussians", False, True),
        ("slit", True, False),
    ],
)
@pytest.mark.parametrize("sampling", ["average", "point"])
def test_jacobian_matches_finite_differences(cti, illumination, trend, along, sampling):
    model, p = _rich_model(
        cti=cti, illumination=illumination, sampling=sampling, trend=trend, along=along
    )
    if illumination in ("hermite", "hermite_cf", "gaussians", "slit"):
        p["lsf"]["illum"] = 0.02 * np.arange(1, model.lsf.n_illum + 1) / model.lsf.n_illum
    ctx = ExposureContext(z_bary=1e-5, airmass=1.2)
    free = [
        ("star", "v"),
        ("wavelength", "coeffs"),
        ("iodine", "k"),
        ("continuum", "coeffs"),
        ("telluric", "water"),
        ("lsf", "illum"),
    ]
    f0, J, labels, _ = model_and_jacobian(model, p, ctx, free)
    assert np.allclose(f0, model.evaluate(p, ctx), rtol=1e-12)
    for col, (c, name, j) in enumerate(labels):
        val = np.atleast_1d(p[c][name]).astype(float)
        h = {"v": 2.0, "k": 1e-4, "water": 1e-3, "illum": 1e-3}.get(name, 1e-4)
        if c == "continuum":
            h = 1.0
        vp, vm = val.copy(), val.copy()
        vp[j] += h
        vm[j] -= h
        pp = {**p, c: {**p[c], name: vp}}
        pm = {**p, c: {**p[c], name: vm}}
        fd = (model.evaluate(pp, ctx) - model.evaluate(pm, ctx)) / (2 * h)
        scale = np.max(np.abs(fd)) + 1e-30
        # CTI columns use the linearized operator (loss frozen): ~1e-3 of it
        tol = 2e-3 if cti else (5e-4 if sampling == "point" else 2e-4)
        assert np.max(np.abs(J[:, col] - fd)) / scale < tol, (c, name, j)


def test_fast_fit_converges_with_a_parameter_held_at_its_bound():
    """A parameter pinned at a bound keeps proposing the same clipped step;
    convergence must judge the step taken, or the block runs to max_iter
    and is reported unconverged (and dropped by the engine's gate)."""
    model, p = _rich_model()
    ctx = ExposureContext(z_bary=2e-5, airmass=1.1)
    truth = {c: dict(d) for c, d in p.items()}
    truth["star"] = {"v": np.array([123.4])}
    data = model.evaluate(truth, ctx)
    sigma = np.sqrt(np.abs(data))
    noisy = data + np.random.default_rng(0).normal(0, 1, data.size) * sigma
    start = {c: dict(d) for c, d in truth.items()}
    start["star"] = {"v": np.array([0.0])}
    start["iodine"] = {"k": np.array([0.9])}
    free = [("star", "v"), ("iodine", "k"), ("continuum", "coeffs")]
    sol = fit_block_fast(
        model, noisy, sigma, ctx, start, free, bounds={("iodine", "k"): (0.8, 0.95)}
    )
    assert sol.params["iodine"]["k"][0] == 0.95
    assert sol.converged and sol.niter < 30


def test_fast_fit_recovers_velocity_and_projection():
    model, p = _rich_model()
    ctx = ExposureContext(z_bary=2e-5, airmass=1.1)
    truth = {c: dict(d) for c, d in p.items()}
    truth["star"] = {"v": np.array([123.4])}
    data = model.evaluate(truth, ctx)
    rng = np.random.default_rng(0)
    sigma = np.sqrt(np.abs(data))
    noisy = data + rng.normal(0, 1, data.size) * sigma
    start = {c: dict(d) for c, d in truth.items()}
    start["star"] = {"v": np.array([0.0])}
    start["wavelength"] = {"coeffs": np.array([0.02, 0.0, 0.0])}
    start["iodine"] = {"k": np.array([1.05])}
    start["continuum"] = {"coeffs": truth["continuum"]["coeffs"] * 1.03}
    free = [("star", "v"), ("wavelength", "coeffs"), ("iodine", "k"), ("continuum", "coeffs")]
    sol = fit_block_fast(model, noisy, sigma, ctx, start, free)
    v, sv = sol.value_sigma("star", "v")
    assert sol.converged
    assert abs(v - 123.4) < 4 * sv
    # noise-free: exact
    sol0 = fit_block_fast(model, data, sigma, ctx, start, free)
    assert abs(sol0.value_sigma("star", "v")[0] - 123.4) < 1e-3
    pr = project_block(model, sol0.params, ctx, data, sigma, free, nseg=4)
    assert np.allclose(pr["vseg"], 123.4, atol=1e-2)
    assert set(pr["shape"]) >= {"lsf_width", "lsf_h3", "star_broad", "star_depth"}
    for val in pr["shape"].values():
        assert abs(val) < 1e-4
    # a shared water step from the Schur complement recovers a water error
    off = {c: dict(d) for c, d in sol0.params.items()}
    off["telluric"] = {"water": np.array([1.2])}
    H, b, lab, _ = schur_terms(model, off, ctx, data, sigma, free, [("telluric", "water")])
    dw = np.linalg.solve(H, b)
    assert abs(1.2 + dw[0] - 1.0) < 0.02


def _projection_setup():
    model, p = _rich_model()
    ctx = ExposureContext(z_bary=2e-5, airmass=1.1)
    truth = {c: dict(d) for c, d in p.items()}
    truth["star"] = {"v": np.array([123.4])}
    data = model.evaluate(truth, ctx)
    sigma = np.sqrt(np.abs(data))
    free = [("star", "v"), ("wavelength", "coeffs"), ("iodine", "k"), ("continuum", "coeffs")]
    return model, truth, ctx, data, sigma, free


def test_projection_masked_segments_are_nan():
    """A segment with no (or too few) unmasked pixels has no velocity: NaN
    with NaN covariance rows and columns, not the block velocity with a
    zero covariance; the other segments are unaffected."""
    model, truth, ctx, data, sigma, free = _projection_setup()
    npx = data.size
    edges = np.linspace(0, npx, 5).astype(int)
    sig = sigma.copy()
    sig[edges[1] : edges[2]] = np.inf  # segment 1 wholly masked
    n3 = edges[4] - edges[3]
    sig[edges[3] : edges[3] + int(0.95 * n3)] = np.inf  # segment 3: 5% left
    pr = project_block(model, truth, ctx, data, sig, free, nseg=4)
    assert list(pr["seg_good"]) == [True, False, True, False]
    assert np.isnan(pr["vseg"][[1, 3]]).all()
    assert np.allclose(pr["vseg"][[0, 2]], 123.4, atol=1e-2)
    cov = pr["vseg_cov"]
    assert np.isnan(cov[[1, 3], :]).all() and np.isnan(cov[:, [1, 3]]).all()
    good = cov[np.ix_([0, 2], [0, 2])]
    assert np.all(np.isfinite(good)) and np.all(np.diag(good) > 0)
    assert np.isnan(pr["shape_v_cov"][:, [1, 3]]).all()
    assert np.isfinite(pr["shape_v_cov"][:, [0, 2]]).all()
    # a lower threshold keeps the 5% segment
    pr2 = project_block(model, truth, ctx, data, sig, free, nseg=4, min_good_fraction=0.01)
    assert list(pr2["seg_good"]) == [True, False, True, True]
    assert np.isfinite(pr2["vseg"][3]) and pr2["vseg_cov"][3, 3] > 0


def test_projection_segment_continuum_absorbs_a_segment_tilt():
    """A continuum tilt inside one segment (which the block's quadratic
    cannot follow) moves that segment's velocity in the plain projection;
    per-segment continuum terms absorb it."""
    model, truth, ctx, data, sigma, free = _projection_setup()
    npx = data.size
    nseg = 4
    edges = np.linspace(0, npx, nseg + 1).astype(int)
    a, b = edges[1], edges[2]
    tilt = np.ones(npx)
    tilt[a:b] += 0.01 * np.linspace(-1, 1, b - a)
    bent = data * tilt
    plain = project_block(model, truth, ctx, bent, sigma, free, nseg=nseg)
    seg = project_block(model, truth, ctx, bent, sigma, free, nseg=nseg, segment_continuum=1)
    # noise-free: the plain projection is biased, the segment continuum not
    bias = np.abs(plain["vseg"] - 123.4)
    assert bias[1] > 1.0, bias
    assert np.all(np.abs(seg["vseg"] - 123.4) < 0.1 * bias[1]), seg["vseg"]
    # on unbent data the option changes nothing but the errors (larger)
    flat = project_block(model, truth, ctx, data, sigma, free, nseg=nseg, segment_continuum=1)
    assert np.allclose(flat["vseg"], 123.4, atol=1e-2)
    base = project_block(model, truth, ctx, data, sigma, free, nseg=nseg)
    assert np.all(np.diag(flat["vseg_cov"]) >= np.diag(base["vseg_cov"]) * (1 - 1e-9))


def _harsh_block(trial, nseg=9):
    """A comb-calibrated-like block (velocity and continuum free) under a
    blaze with a floor, blaze-floor and telluric masks, and one segment
    whose surviving pixels are a cluster just above the segment gate. Returns
    (model, params, ctx, data, sigma, free, v) after the block fit, or None
    when the draw leaves too little."""
    model, p = _rich_model()
    ctx = ExposureContext(z_bary=2e-5, airmass=1.1)
    truth = {c: dict(d) for c, d in p.items()}
    truth["star"] = {"v": np.array([123.4])}
    npx = model.pixels.size
    edges = np.linspace(0, npx, nseg + 1).astype(int)
    rng = np.random.default_rng(trial)
    scale = 10 ** rng.uniform(1, 6)
    x = np.linspace(-1, 1, npx)
    floor = 10 ** rng.uniform(-5, -2)
    blaze = np.clip(np.cos(0.5 * np.pi * x * rng.uniform(0.9, 1.3)) ** 2, floor, None)
    clean = model.evaluate(truth, ctx) * scale * blaze
    sigma = np.sqrt(clean + 25.0)
    data = clean + rng.normal(0, 1, npx) * sigma
    sig = sigma.copy()
    sig[blaze < 10 ** rng.uniform(-3, -1)] = np.inf
    for _ in range(rng.integers(0, 12)):
        c = rng.integers(0, npx)
        h = rng.integers(2, 60)
        sig[max(0, c - h) : c + h] = np.inf
    j = rng.integers(0, nseg)
    a, b = edges[j], edges[j + 1]
    keep = rng.integers(a, b - 20)
    n = rng.integers(int(0.1 * (b - a)) + 1, b - a)
    m = np.ones(npx, bool)
    m[a:b] = False
    m[keep : keep + n] = True
    sig[~m] = np.inf
    d, s = data / blaze, sig / blaze
    free = [("star", "v"), ("continuum", "coeffs")]
    start = {c: dict(v) for c, v in truth.items()}
    start["continuum"] = {"coeffs": np.asarray(truth["continuum"]["coeffs"]) * scale}
    sol = fit_block_fast(model, d, s, ctx, start, free)
    assert sol.chi2 / sol.ndata < 3
    return model, sol.params, ctx, d, s, free, sol.value_sigma("star", "v")[0]


# draws on which the normal-equations projection returned segment
# velocities 30-990 sigma off with tiny errors (clustered or partly
# masked segments; degenerate velocity columns)
HARSH = (9, 32, 41, 54, 72, 84, 95, 127, 194, 286)


@pytest.mark.parametrize("trial", HARSH)
@pytest.mark.parametrize("segcont", [None, 2])
def test_projection_never_returns_a_confident_wrong_segment(trial, segcont):
    """Partly masked, clustered or low-flux segments: every segment velocity
    the projection returns is consistent with the block velocity within its
    error (it is the same noise realization); degenerate segments are NaN
    and flagged 2, never a tiny error."""
    model, prm, ctx, d, s, free, v = _harsh_block(trial)
    pr = project_block(model, prm, ctx, d, s, free, nseg=9, segment_continuum=segcont)
    sd = np.sqrt(np.diag(pr["vseg_cov"]))
    ok = pr["seg_flag"] == 0
    assert np.all(np.isfinite(pr["vseg"][ok])) and np.all(sd[ok] > 0)
    assert np.all(np.abs(pr["vseg"][ok] - v) < 5 * sd[ok]), (pr["vseg"] - v, sd)
    assert np.all(np.isnan(pr["vseg"][~ok])) and np.all(np.isnan(sd[~ok]))


def test_projection_solve_is_scale_free_and_flags_degenerate_columns():
    from specfast.doppler.fastfit import _lstsq

    rng = np.random.default_rng(1)
    n = 500
    X = rng.normal(size=(n, 4))
    X[:, 3] = 2.0 * X[:, 0] - X[:, 1]  # exactly degenerate with 0 and 1
    X = X * np.array([1e-8, 1.0, 1e6, 1.0])  # scales many decades apart
    beta = np.array([3e8, -2.0, 5e-7, 0.0])
    r = X @ beta + rng.normal(size=n)
    coef, C, ident, vif = _lstsq(X, r)
    assert list(ident) == [False, False, True, False]
    assert np.isnan(coef[[0, 1, 3]]).all() and np.isnan(C[0]).all()
    # the identifiable coefficient is estimated, with an honest error
    assert abs(coef[2] - beta[2]) < 5 * np.sqrt(C[2, 2]) and vif[2] < 1.1
    # well-posed, badly scaled: matches the scaled exact solution
    Y = X[:, :3]
    c, Cy, ident, vif = _lstsq(Y, r)
    assert ident.all() and np.all(vif >= 1 - 1e-9)
    ref = np.linalg.lstsq(Y / np.abs(Y).max(0), r, rcond=None)[0] / np.abs(Y).max(0)
    assert np.allclose(c, ref, rtol=1e-8)


def test_segment_continuum_basis_lives_on_the_unmasked_pixels():
    from specfast.doppler.fastfit import _segment_continuum

    base = np.ones(100)
    w = np.zeros(100)
    w[80:90] = 1.0  # a cluster at the end of the segment 0..99
    cols = _segment_continuum(base, w, 0, 100, 2)
    g = cols[80:90]
    # Legendre on u in [-1, 1] across the cluster: well conditioned there
    assert np.allclose(g[[0, -1], 1], [-1.0, 1.0])
    assert np.linalg.cond(g) < 10


@pytest.mark.parametrize("sampling", ["average", "point"])
def test_template_operator_matches_model(sampling):
    from specfast.doppler.template import block_pixel_operator

    model, p = _rich_model(sampling=sampling)
    ctx = ExposureContext()
    op = block_pixel_operator(model, p, ctx, include_cti=False)
    f = model.evaluate(p, ctx)
    assert np.max(np.abs(op @ model.fine_spectrum(p, ctx) - f)) < 1e-10 * np.max(f)


def test_linear_iodine_scaling():
    from specfast.doppler import IodineCell

    ln = np.linspace(8.6, 8.7, 50)
    t = np.linspace(0.3, 1.0, 50)
    a = IodineCell.from_transmission(ln, t, scaling="linear")
    out = a.evaluate({"k": np.array([0.5])}, ln, ExposureContext())
    assert np.allclose(out, 1 + 0.5 * (t - 1))


def test_iodine_transmission_interpolation():
    from specfast.doppler import IodineCell

    ln = np.linspace(8.6, 8.7, 50)
    t = np.linspace(0.3, 1.0, 50)
    a = IodineCell.from_transmission(ln, t)  # default: linear in transmission
    b = IodineCell.from_transmission(ln, t, interp="tau")
    x = 0.5 * (ln[1:] + ln[:-1])
    ka = {"k": np.array([1.0])}
    assert np.allclose(a.evaluate(ka, ln, ExposureContext()), t)
    assert np.allclose(a.evaluate(ka, x, ExposureContext()), 0.5 * (t[1:] + t[:-1]))
    assert not np.allclose(b.evaluate(ka, x, ExposureContext()), 0.5 * (t[1:] + t[:-1]))


@pytest.mark.parametrize("sampling", ["average", "point"])
def test_cti_offset_matches_the_model_for_both_samplings(sampling):
    """template.cti_offset is the CTI part of the model: evaluate() minus the
    model without CTI. With ``sampling: point`` it used pixel edges where the
    model samples centres, so it crashed on a length mismatch (review finding)."""
    from specfast.doppler.template import cti_offset

    model, p = _rich_model(cti=True, sampling=sampling)
    ctx = ExposureContext(z_bary=0.0, airmass=1.0)
    off = cti_offset(model, p, ctx)
    flux = model.pixel_factor(p, ctx) * model.broaden_and_bin(
        model.fine_spectrum(p, ctx), *model.node_kernels(p, ctx), model.ln_sample(p, ctx)
    )
    np.testing.assert_allclose(off, model.evaluate(p, ctx) - flux, rtol=0, atol=1e-12)
    assert np.abs(off).max() > 0
