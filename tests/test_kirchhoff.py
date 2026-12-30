"""Tests of wpg.kirchhoff: direct Fresnel-Kirchhoff propagation against analytic Gaussian beams and SRW."""
import warnings

import numpy as np
import pytest

from wpg.generators import build_gauss_wavefront, build_gauss_wavefront_xy
from wpg.kirchhoff import kernel_1d, propagate_wavefront
from wpg.wavefront import Wavefront

EKEV, SIG = 9.0, 20e-6
LAM = 1.23984198e-6 / (EKEV * 1e3)
ZR = 4 * np.pi * SIG ** 2 / LAM          # Rayleigh length for rms intensity size SIG (w0 = 2*SIG)


def gauss1d(x, z):
    """Analytic 1D Gaussian field at distance z from the waist, SRW phase sign, no exp(ikz)."""
    q0 = -1j * ZR
    q = z + q0
    return np.sqrt(q0 / q) * np.exp(1j * np.pi * x ** 2 / (LAM * q))


def field(w):
    a = w.data.arrEhor
    return a[..., 0].astype(complex) + 1j * a[..., 1]


def rms_x(w, k=0):
    m = w.params.Mesh
    x = np.linspace(m.xMin, m.xMax, m.nx)
    p = (np.abs(field(w)[:, :, k]) ** 2).sum(axis=0)
    p = p / p.sum()
    mu = (x * p).sum()
    return np.sqrt(((x - mu) ** 2 * p).sum())


def power(w):
    m = w.params.Mesh
    dx, dy = (m.xMax - m.xMin) / (m.nx - 1), (m.yMax - m.yMin) / (m.ny - 1)
    return (np.abs(field(w)) ** 2).sum() * dx * dy


@pytest.mark.parametrize('z', [0.01, 0.2, 5.0, 10 * ZR])
@pytest.mark.parametrize('interp', ['sinc', 'linear', 'constant'])
def test_kernel_matches_analytic_gauss(z, interp):
    x_in = np.linspace(-6 * SIG, 6 * SIG, 201)
    sz = SIG * np.sqrt(1 + (z / ZR) ** 2)
    x_out = np.linspace(-6 * sz, 6 * sz, 151)
    ref = gauss1d(x_out, z)
    err = np.abs(kernel_1d(x_in, x_out, LAM, z, interp=interp) @ gauss1d(x_in, 0.0) - ref).max()
    assert err / np.abs(ref).max() < {'sinc': 1e-4, 'linear': 1e-3, 'constant': 2e-2}[interp]


def test_kernel_with_curvature_reaches_waist():
    """A converging beam 5 zR before the waist: the field at the waist from the curvature-aware kernel."""
    z0 = 5 * ZR
    s0 = SIG * np.sqrt(26)
    x_in = np.linspace(-6 * s0, 6 * s0, 301)
    q_in = -z0 - 1j * ZR
    radius = (1 / q_in).real ** -1                     # SRW Rx of the input wave (negative: converging)
    amp = gauss1d(x_in, -z0) * np.exp(-1j * np.pi * x_in ** 2 / (LAM * radius))
    x_out = np.linspace(-6 * SIG, 6 * SIG, 151)
    out = kernel_1d(x_in, x_out, LAM, z0, radius) @ amp
    ref = gauss1d(x_out, 0.0)
    c = np.vdot(ref, out) / abs(np.vdot(ref, out))     # constant (Gouy) phase is not compared
    assert np.abs(out / c - ref).max() / np.abs(ref).max() < 1e-4


@pytest.fixture(scope='module')
def gauss_mono():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return Wavefront(build_gauss_wavefront_xy(151, 151, EKEV, -6 * SIG, 6 * SIG, -6 * SIG, 6 * SIG, SIG, SIG, 0.0))


def test_wavefront_10_rayleigh_lengths(gauss_mono):
    """Lyuba's test: 10 Rayleigh lengths, beam size and power against the analytic Gaussian beam."""
    z = 10 * ZR
    expect = SIG * np.sqrt(101)
    xo = np.linspace(-6 * expect, 6 * expect, 151)
    w = propagate_wavefront(gauss_mono, z, xo, xo)
    assert rms_x(w) == pytest.approx(expect, rel=1e-3)
    assert power(w) == pytest.approx(power(gauss_mono), rel=1e-3)
    assert w._srwl_wf.mesh.zStart == pytest.approx(gauss_mono._srwl_wf.mesh.zStart + z)
    assert w.params.Mesh.nx == 151 and w.params.Mesh.xMax == pytest.approx(xo[-1])


def test_forward_and_back(gauss_mono):
    z = 2.0
    w1 = propagate_wavefront(gauss_mono, z)
    w2 = propagate_wavefront(w1, -z)
    e0, e2 = field(gauss_mono)[:, :, 0], field(w2)[:, :, 0]
    assert np.abs(e2 - e0).max() / np.abs(e0).max() < 2e-3


def test_time_domain_pulse_matches_frequency_domain():
    """Time slices with avgPhotEn and frequency slices with their own energies agree for a 3 fs pulse."""
    def pulse():
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return Wavefront(build_gauss_wavefront(71, 71, 12, EKEV, -6 * SIG, 6 * SIG, -6 * SIG, 6 * SIG,
                                                   3e-15, SIG, SIG, 0.0))
    z = 10 * ZR
    xo = np.linspace(-6 * SIG * np.sqrt(101), 6 * SIG * np.sqrt(101), 71)
    wt = propagate_wavefront(pulse(), z, xo, xo)
    wf = pulse()
    wf.set_electric_field_representation('f')
    wf = propagate_wavefront(wf, z, xo, xo)
    wf.set_electric_field_representation('t')
    et, ef = field(wt), field(wf)
    assert wt.params.wDomain == 'time' and wt.params.Mesh.nSlices == 12
    assert np.abs(np.abs(et) ** 2 - np.abs(ef) ** 2).max() / (np.abs(ef) ** 2).max() < 1e-3


def test_angular_representation_refused(gauss_mono):
    w = Wavefront(build_gauss_wavefront_xy(32, 32, EKEV, -6 * SIG, 6 * SIG, -6 * SIG, 6 * SIG, SIG, SIG, 0.0))
    w.set_electric_field_representation('a') if hasattr(w, 'set_electric_field_representation') else None
    if w.params.wSpace == 'R-space':
        pytest.skip('no angular representation in this SRW build')
    with pytest.raises(ValueError):
        propagate_wavefront(w, 1.0)


def _converging():
    """Gaussian beam 5 zR before the waist, mesh +-6 sigma, 201 points: its curvature phase is
    resolved on this mesh (0.45 rad between edge points); removing 10 times the curvature leaves ~4 rad."""
    s0 = SIG * np.sqrt(26)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return Wavefront(build_gauss_wavefront_xy(201, 201, EKEV, -6 * s0, 6 * s0, -6 * s0, 6 * s0,
                                                  SIG, SIG, -5 * ZR))


def test_wrong_radius_warns_and_given_radius_works():
    w = _converging()
    rx_true = w._srwl_wf.Rx
    xo = np.linspace(-6 * SIG, 6 * SIG, 101)
    with pytest.warns(UserWarning, match='phase'):
        propagate_wavefront(w, 5 * ZR, xo, xo, radius=(rx_true / 10, rx_true / 10))
    with warnings.catch_warnings():
        warnings.simplefilter('error')       # the right radius gives no warning
        good = propagate_wavefront(w, 5 * ZR, xo, xo, radius=(rx_true, rx_true))
    assert rms_x(good) == pytest.approx(SIG, rel=2e-3)


def test_auto_radius_ignores_wrong_srw_radius():
    """A wrong Rx, Ry in the wavefront (here +5 m for a converging beam) is not used by radius='auto'."""
    w = _converging()
    w._srwl_wf.Rx = w._srwl_wf.Ry = 5.0
    xo = np.linspace(-6 * SIG, 6 * SIG, 101)
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        good = propagate_wavefront(w, 5 * ZR, xo, xo)
    assert rms_x(good) == pytest.approx(SIG, rel=2e-3)
    with pytest.warns(UserWarning, match='phase'):
        bad = propagate_wavefront(w, 5 * ZR, xo, xo, radius='srw')
    assert abs(rms_x(bad) / SIG - 1) > 1e-2


def test_result_works_in_srw_chain_and_hdf5(gauss_mono, tmp_path):
    """The output wavefront is a normal SRW wavefront: an SRW drift after it and HDF5 storage work."""
    from srwpy import srwlib
    w = propagate_wavefront(gauss_mono, 0.5 * ZR)
    srwlib.srwl.PropagElecField(w._srwl_wf, srwlib.SRWLOptC([srwlib.SRWLOptD(9.5 * ZR)],
                                [[0, 0, 1.0, 1, 0, 12.0, 1.2, 12.0, 1.2, 0, 0, 0]]))
    assert rms_x(w) == pytest.approx(SIG * np.sqrt(101), rel=1e-3)
    f = tmp_path / 'k.h5'
    w.store_hdf5(str(f))
    w2 = Wavefront()
    w2.load_hdf5(str(f))
    assert np.array_equal(w2.data.arrEhor, w.data.arrEhor)
