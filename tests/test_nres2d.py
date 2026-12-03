"""Own extraction of NRES 2-D frames (specfast.converters.nres2d) on synthetic images."""

import numpy as np

from specfast.converters.nres2d import (
    horne_extract,
    interorder_background,
    leakage_coefficient,
    mirrored_centre,
    trace_centres,
)

NY, NX = 200, 256
SIG = 1.6


def gauss_rows(c, h=11):
    """(h, NX) profile around centre c (array over columns) and the rows used."""
    lo = np.floor(c).astype(int) - h // 2
    rows = lo[None, :] + np.arange(h)[:, None]
    return np.exp(-0.5 * ((rows - c[None, :]) / SIG) ** 2), rows


def synth_frame(rng, bkg_level=40.0, star=500.0, thar=None, leak=0.0):
    x = np.arange(NX)
    c_thar = 60.0 + 0.01 * x
    c_sci = c_thar + 20.0
    img = np.zeros((NY, NX))
    yy = np.arange(NY)[:, None]
    # smooth background: plane in y and x
    img += bkg_level * (1 + 0.3 * (yy / NY)) * (1 + 0.1 * x[None, :] / NX)
    sci_flux = star * (1 + 0.2 * np.sin(x / 15.0))
    img += (
        sci_flux[None, :]
        * np.exp(-0.5 * ((yy - c_sci[None, :]) / SIG) ** 2)
        / (np.sqrt(2 * np.pi) * SIG)
    )
    if thar is not None:
        img += (
            thar[None, :]
            * np.exp(-0.5 * ((yy - c_thar[None, :]) / SIG) ** 2)
            / (np.sqrt(2 * np.pi) * SIG)
        )
        c_unlit = mirrored_centre(c_thar, c_sci)
        img += (
            leak
            * thar[None, :]
            * np.exp(-0.5 * ((yy - c_unlit[None, :]) / SIG) ** 2)
            / (np.sqrt(2 * np.pi) * SIG)
        )
    noisy = rng.poisson(np.clip(img, 0, None)).astype(float) + rng.normal(0, 7.3, img.shape)
    return noisy, img, c_thar, c_sci, sci_flux


def test_trace_centres_recovers_centroid():
    traces = np.zeros((NY, NX), int)
    prof = np.zeros((NY, NX))
    c = 50.3 + 0.02 * np.arange(NX)
    P, rows = gauss_rows(c)
    for i in range(rows.shape[0]):
        traces[rows[i], np.arange(NX)] = 3
        prof[rows[i], np.arange(NX)] = P[i]
    cen = trace_centres(traces, prof)
    assert cen.shape == (4, NX)
    assert np.all(np.isnan(cen[1]))
    assert np.allclose(cen[3], c, atol=0.01)


def test_mirrored_centre():
    assert np.allclose(mirrored_centre(np.array([10.0]), np.array([30.0])), -10.0)


def test_background_removes_pedestal_and_extraction_is_unbiased():
    rng = np.random.default_rng(1)
    noisy, truth, c_thar, c_sci, flux = synth_frame(rng)
    B = interorder_background(noisy, [c_thar, c_sci, mirrored_centre(c_thar, c_sci)])
    yy = np.arange(NY)[:, None]
    x = np.arange(NX)
    true_bkg = 40.0 * (1 + 0.3 * (yy / NY)) * (1 + 0.1 * x[None, :] / NX)
    # background at the science trace within a few percent
    rows = np.round(c_sci).astype(int)
    assert np.median(np.abs(B[rows, x] - true_bkg[rows, x]) / true_bkg[rows, x]) < 0.05
    P, r = gauss_rows(c_sci)
    D = noisy[r, x[None, :]]
    f, v, use = horne_extract(D, P, B[r, x[None, :]])
    f0, _, _ = horne_extract(D, P, None)
    # with background subtracted the flux is unbiased; without it, a pedestal remains
    assert abs(np.median(f / flux) - 1) < 0.02
    assert np.median(f0 / flux) > 1.1
    # error bars match the scatter
    z = (f - flux) / np.sqrt(v)
    assert 0.8 < np.std(z) < 1.25


def test_horne_rejects_cosmic_ray():
    rng = np.random.default_rng(2)
    noisy, truth, c_thar, c_sci, flux = synth_frame(rng, bkg_level=0.0)
    x = np.arange(NX)
    P, r = gauss_rows(c_sci)
    D = noisy[r, x[None, :]].copy()
    D[5, 100] += 5000.0
    f, v, use = horne_extract(D, P, np.zeros_like(D))
    assert not use[5, 100]
    assert abs(f[100] - flux[100]) < 6 * np.sqrt(v[100])


def test_leakage_coefficient_recovers_injected_crosstalk():
    rng = np.random.default_rng(4)
    thar = np.full(NX, 50.0)
    lines = rng.choice(np.arange(10, NX - 10), 25, replace=False)
    thar[lines] += rng.uniform(2e4, 1e5, lines.size)
    thar = np.convolve(thar, np.exp(-0.5 * (np.arange(-4, 5) / 1.2) ** 2), mode="same")
    for leak in (0.0, 2e-3):
        noisy, truth, c_thar, c_sci, flux = synth_frame(rng, thar=thar, leak=leak)
        B = interorder_background(noisy, [c_thar, c_sci, mirrored_centre(c_thar, c_sci)])
        x = np.arange(NX)
        cu = mirrored_centre(c_thar, c_sci)
        Pu, ru = gauss_rows(cu)
        fu, vu, _ = horne_extract(noisy[ru, x[None, :]], Pu, B[ru, x[None, :]], clip=50.0)
        Pt, rt = gauss_rows(c_thar)
        ft, _, _ = horne_extract(noisy[rt, x[None, :]], Pt, B[rt, x[None, :]], clip=50.0)
        k, err = leakage_coefficient(fu, ft, vu, width=15)
        assert abs(k - leak) < 4 * err + 2e-4
