# -*- coding: utf-8 -*-
"""Regression tests for the fixes of WPG_notes/review/core.md (items 1-7, 10-12, 14-18).

Test wavefront as in tests/test_wpg.py::_gauss_wavefront: 5 keV, 270 m from the waist,
RMS intensity size at the waist sigX = 12.0 um, RMS intensity divergence
theta = lam / (4 pi sigX) = 1.644 urad, RMS pulse duration of intensity 0.120 fs.
RMS intensity size after a drift z from the waist: sigma(z) = sqrt(sigX^2 + (theta z)^2).
"""
import warnings

import numpy as np
import pytest

EKEV = 5.0
D2WAIST = 270.
QNC = 0.1
THETA = (17.2 - 6.4 * np.sqrt(QNC)) * 1e-6 / EKEV ** 0.85 / 2.35  # 1.644e-6 rad
SIGX0 = 12.4e-10 / (EKEV * 4 * np.pi * THETA)
TAU = 0.12e-15


def _wf(nx=200, nz=3, ny=None, sigy_factor=1.0):
    import wpg
    from wpg.generators import build_gauss_wavefront
    ny = nx if ny is None else ny
    xmax = THETA * D2WAIST * 3.5
    ymax = xmax * ny / nx
    srw_wf = build_gauss_wavefront(nx, ny, nz, EKEV, -xmax, xmax, -ymax, ymax, TAU,
                                   SIGX0, SIGX0 * sigy_factor, D2WAIST)
    return wpg.Wavefront(srw_wf)


def _sigma(sig0, z):
    lam = 12.398419843320026e-10 / EKEV
    return np.sqrt(sig0 ** 2 + (lam / (4 * np.pi * sig0) * z) ** 2)


def _rms(axis, profile):
    p = np.asarray(profile, dtype=float)
    c = (axis * p).sum() / p.sum()
    return np.sqrt(((axis - c) ** 2 * p).sum() / p.sum())


def _state(wf):
    m = wf._srwl_wf.mesh
    return (wf.params.wSpace, wf.params.wDomain, m.xStart, m.xFin, m.yStart, m.yFin, m.eStart, m.eFin,
            np.array(wf._srwl_wf.arEx, dtype='float32').copy(), np.array(wf._srwl_wf.arEy, dtype='float32').copy())


def _assert_same_state(s0, s1):
    assert s0[:8] == s1[:8]
    np.testing.assert_array_equal(s0[8], s1[8])
    np.testing.assert_array_equal(s0[9], s1[9])


# ------------------------------------------------------------- 1. Q-space profile and divergence

def test_divergence_in_radians():
    """core.md 1: was (sigma, x0, a) tuples with sigma_qx = -9.10e3 (1/m, R-space profile)."""
    wf = _wf(nx=200, nz=3)
    sx, sy = wf.divergence
    assert isinstance(sx, float) and isinstance(sy, float)
    assert sx == pytest.approx(THETA, rel=0.01)
    assert sy == pytest.approx(THETA, rel=0.01)


def test_q_profiles_not_swapped():
    """core.md 1: get_profile('qx') was the R-space y-profile; sigY = 2 sigX -> theta_y = theta / 2."""
    wf = _wf(nx=200, nz=3, sigy_factor=2.0)
    rms_qx = _rms(wf.get_axis('qx'), wf.get_profile('qx'))
    rms_qy = _rms(wf.get_axis('qy'), wf.get_profile('qy'))
    assert rms_qx == pytest.approx(THETA, rel=0.01)
    assert rms_qy == pytest.approx(THETA / 2, rel=0.01)


# ------------------------------------------------------------- 2, 3. getters keep the representation

@pytest.mark.parametrize('call', [
    lambda wf: wf.get_axis('qx'),
    lambda wf: wf.get_axis('qy'),
    lambda wf: wf.get_pixel_size('qx'),
    lambda wf: wf.get_profile('qx'),
    lambda wf: wf.get_beam_width('qy'),
    lambda wf: wf.divergence,
    lambda wf: wf.get_axis('f'),
    lambda wf: wf.get_pixel_size('f'),
    lambda wf: wf.get_profile('f'),
])
def test_getters_do_not_change_wavefront(call):
    """core.md 2, 3: getters made FFTs of the user wavefront (mesh shift -0.5 px, |dI|/I = 1.5 %)
    and left it in another domain."""
    wf = _wf(nx=200, nz=3)
    s0 = _state(wf)
    call(wf)
    _assert_same_state(s0, _state(wf))


def test_getters_q_space_frequency_wavefront():
    """core.md 3: Q-space, frequency domain -> get_axis('t') left the wavefront in time domain."""
    wf = _wf(nx=64, nz=3)
    wf.set_electric_field_representation('a')
    wf.set_electric_field_representation('f')
    s0 = _state(wf)
    wf.get_axis('t')
    wf.get_profile('x')
    wf.get_pixel_size('y')
    _assert_same_state(s0, _state(wf))
    assert (wf.params.wSpace, wf.params.wDomain) == ('Q-space', 'frequency')


def test_odd_nx_getter_keeps_field_finite():
    """core.md 2: nx = 101 -> one get_axis('qx') gave 10239 NaN in the user field."""
    wf = _wf(nx=101, nz=3)
    s0 = _state(wf)
    wf.get_axis('qx')
    _assert_same_state(s0, _state(wf))
    assert np.isfinite(np.asarray(wf._srwl_wf.arEx)).all()


def test_time_profile_of_frequency_domain_wavefront():
    """core.md 3: get_profile('t') took intensity before the change of domain (returned the spectrum)."""
    wf_t = _wf(nx=40, nz=21)
    wf_f = _wf(nx=40, nz=21)
    wf_f.set_electric_field_representation('f')
    p_t = wf_t.get_profile('t')
    p_f = wf_f.get_profile('t')
    # shapes are compared: SRW 4.2.1 round trip time -> frequency -> time multiplies the intensity
    # by (nSlices / (nSlices - 1))**2 = 1.1025 for 21 slices
    np.testing.assert_allclose(p_f / p_f.max(), p_t / p_t.max(), rtol=0, atol=1e-3)
    # the central time is 0 in one domain and about 1e-31 s after the round trip on Linux (rounding),
    # so the absolute tolerance is a millionth of the axis step
    t = wf_t.get_axis('t')
    np.testing.assert_allclose(wf_f.get_axis('t'), t, rtol=1e-6, atol=1e-6 * (t[1] - t[0]))


# ------------------------------------------------------------- 4, 5. gaussian fit

def test_pulse_duration():
    """core.md 4: 41 slices, TAU = 0.120 fs -> pulse_duration gave sigma = -0.0386 fs (tuple)."""
    wf = _wf(nx=60, nz=41)
    tau = wf.pulse_duration
    assert isinstance(tau, float)
    assert tau == pytest.approx(TAU, rel=0.01)


def test_beam_width_positive():
    """core.md 5: get_beam_width('x') gave sigma = -4.4405e-4 m, analytic +4.4405e-4 m."""
    wf = _wf(nx=200, nz=3)
    sigma, x0, a = wf.get_beam_width('x')
    assert sigma == pytest.approx(_sigma(SIGX0, D2WAIST), rel=1e-3)
    assert abs(x0) < 1e-3 * sigma
    assert a == pytest.approx(wf.get_profile('x').max(), rel=0.01)


# ------------------------------------------------------------- 6. pixel size

def test_pixel_size_is_mesh_step():
    """core.md 6: step was (max - min)/n, 1.0 % (nx = 100) and 5.0 % (21 slices) smaller."""
    wf = _wf(nx=100, nz=21)
    for axis in ['x', 'y', 't', 'qx', 'f']:
        values = wf.get_axis(axis)
        assert wf.get_pixel_size(axis) == pytest.approx(values[1] - values[0], rel=1e-9), axis


# ------------------------------------------------------------- 7. profile through the centre, axes order

def test_profile_center_and_axes():
    """core.md 7: get_profile('x', method='center') returned an array (200, 3)."""
    wf = _wf(nx=64, ny=96, nz=5, sigy_factor=2.0)
    intensity = wf.get_intensity()
    ny, nx, ns = intensity.shape
    np.testing.assert_array_equal(wf.get_profile('x', method='center'), intensity[ny // 2, :, ns // 2])
    np.testing.assert_array_equal(wf.get_profile('y', method='center'), intensity[:, nx // 2, ns // 2])
    np.testing.assert_array_equal(wf.get_profile('t', method='center'), intensity[ny // 2, nx // 2, :])
    np.testing.assert_allclose(wf.get_profile('x', method='sum'), intensity.sum(axis=(0, 2)))
    assert wf.get_profile('x').shape == (nx,)
    assert wf.get_profile('y').shape == (ny,)
    assert wf.get_profile('qx', method='center').shape == (nx,)
    # x and y are not swapped: sigma_y at the waist is 2 times larger -> 2 times smaller at 270 m
    assert _rms(wf.get_axis('x'), wf.get_profile('x')) == pytest.approx(_sigma(SIGX0, D2WAIST), rel=0.01)
    assert _rms(wf.get_axis('y'), wf.get_profile('y')) == pytest.approx(_sigma(2 * SIGX0, D2WAIST), rel=0.01)


# ------------------------------------------------------------- 10, 11. polarization

def _wf_two_pol():
    wf = _wf(nx=64, nz=3)
    ey = 0.5j * wf.get_efield('horizontal')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        wf.data.arrEver = np.stack([ey.real, ey.imag], axis=-1).astype('float32')
    return wf, ey


def test_parts_default_horizontal_and_total_rejected():
    """core.md 10: 'total' (default) returned only Ex silently: 52 % off Re Ex + Re Ey."""
    wf, ey = _wf_two_pol()
    ex = wf.get_efield('horizontal')
    np.testing.assert_array_equal(wf.get_real_part(), wf.get_real_part(polarization='horizontal'))
    np.testing.assert_array_equal(wf.get_imag_part(), wf.get_imag_part(polarization='horizontal'))
    np.testing.assert_allclose(wf.get_real_part(polarization='vertical'), ey.real,
                               atol=1e-6 * np.abs(ey).max())
    ph = wf.get_phase()
    assert np.abs(np.angle(np.exp(1j * (ph - np.angle(ex))))).max() < 1e-5
    for f in (wf.get_real_part, wf.get_imag_part, wf.get_phase):
        with pytest.raises(ValueError, match='total'):
            f(polarization='total')


def test_efield_vertical():
    """core.md 11: get_efield('vertical') -> ValueError: could not broadcast (200,200,3) into (200,200,3,0)."""
    wf, ey = _wf_two_pol()
    ev = wf.get_efield('vertical')
    assert ev.shape == (64, 64, 3)
    np.testing.assert_allclose(ev, ey, atol=1e-6 * np.abs(ey).max())


# ------------------------------------------------------------- 12. beamline: groups after Empty

def _named_drift(name, length):
    from wpg.optical_elements import Drift
    d = Drift(length)
    d.name = name
    return d


def test_beamline_names_in_all_groups():
    """core.md 12: append(d1), append(Empty()), append(d2) -> index {'d1': 0}, KeyError 'd2'."""
    from wpg.beamline import Beamline
    from wpg.optical_elements import Empty, Use_PP
    b = Beamline()
    d1, d2, d3 = _named_drift('d1', 1.), _named_drift('d2', 2.), _named_drift('d3', 3.)
    b.append(d1, Use_PP())
    b.append(Empty(), Use_PP(zoom=2.))
    b.append(d2, Use_PP())
    b.append(d3, Use_PP())
    assert len(b.propagation_options) == 2
    assert b.index == {'d1': 0, 'd2': 1, 'd3': 2}

    b.edit_element_property('d2', 'L', 3.)
    assert d2.L == 3.
    assert b.get_element_properties('d2')['L'] == 3.
    new_pp = Use_PP(zoom=1.5)
    b.edit_propagation_parameters('d3', new_pp)
    assert b.propagation_options[1]['propagation_parameters'][1] == new_pp.get_srw_pp()

    d4 = _named_drift('d4', 4.)
    b.replace_element('d3', d4)
    assert b.propagation_options[1]['optical_elements'][1] is d4

    b.remove_element('d2')
    assert b.index == {'d1': 0, 'd4': 1}
    assert len(b.propagation_options[1]['propagation_parameters']) == 1

    b.crop_beamline('d1')
    assert len(b.propagation_options) == 1
    assert b.index == {'d1': 0}


def test_beamline_empty_first():
    """Empty as the first (or only) element: SRW 4.2.1 rejects SRWLOptC([], [pp])."""
    from wpg.beamline import Beamline
    from wpg.optical_elements import Empty, Use_PP
    wf = _wf(nx=64, nz=3)
    wf.set_electric_field_representation('f')
    r0, nx0, z0 = wf.params.Mesh.xMax - wf.params.Mesh.xMin, wf.params.Mesh.nx, wf.params.Mesh.zCoord
    b = Beamline()
    b.append(Empty(), Use_PP(zoom=2., sampling=0.5))
    b.propagate(wf)
    m = wf.params.Mesh
    assert (m.xMax - m.xMin) / r0 == pytest.approx(2., rel=0.03)
    assert m.nx == pytest.approx(nx0, abs=2)
    assert m.zCoord == z0


def test_beamline_crop_and_drift_after_empty():
    """Drift after Empty is propagated and its length is added to zCoord."""
    from wpg.beamline import Beamline
    from wpg.optical_elements import Empty, Use_PP
    wf = _wf(nx=200, nz=3)
    wf.set_electric_field_representation('f')
    b = Beamline()
    b.append(Empty(), Use_PP())
    b.append(_named_drift('d1', 5.), Use_PP())
    b.propagate(wf)
    assert wf.params.Mesh.zCoord == pytest.approx(D2WAIST + 5.)
    assert wf.get_beam_width('x')[0] == pytest.approx(_sigma(SIGX0, D2WAIST + 5.), rel=1e-3)


# ------------------------------------------------------------- 14-16. HDF5

def test_store_list_of_strings(tmp_path):
    """core.md 14: ['a', 'bb'] -> TypeError: No conversion path for dtype('<U2'); 16: str came back as bytes."""
    wf = _wf(nx=20, nz=3)
    wf.custom_fields['/misc/list_str'] = ['a', 'bb']
    wf.custom_fields['/misc/text'] = 'hello'
    fn = str(tmp_path / 'wf.h5')
    wf.store_hdf5(fn)
    import wpg
    wf2 = wpg.Wavefront()
    wf2.load_hdf5(fn)
    assert list(wf2.custom_fields['misc']['list_str']) == ['a', 'bb']
    assert wf2.custom_fields['misc']['text'] == 'hello'


def test_load_clears_custom_fields(tmp_path):
    """core.md 15: custom fields of the previous file stayed after load_hdf5."""
    import wpg
    wf = _wf(nx=20, nz=3)
    fn = str(tmp_path / 'wf.h5')
    wf.store_hdf5(fn)
    wf2 = wpg.Wavefront()
    wf2.custom_fields['/misc/old'] = 'from the previous file'
    wf2.load_hdf5(fn)
    assert '/misc/old' not in wf2.custom_fields
    assert 'misc' not in wf2.custom_fields


def test_hdf5_keeps_srw_moments(tmp_path):
    """store_hdf5 + load_hdf5 lost the SRW moments, and a drift with the semi-analytical treatment
    after loading gave another mesh than for the wavefront in memory."""
    import wpg
    from srwpy.srwlib import srwl
    from wpg.optical_elements import Aperture, Drift, Use_PP
    wf = _wf(nx=64, nz=4)
    srwl.SetRepresElecField(wf._srwl_wf, 'f')
    bl = wpg.Beamline()
    bl.append(Drift(5.), Use_PP(semi_analytical_treatment=1))  # SRW computes the moments here
    # the aperture cuts the field: moments computed anew from it differ from the ones SRW keeps
    size = 0.5 * THETA * D2WAIST
    bl.append(Aperture('r', 'a', size, size), Use_PP())
    bl.propagate(wf)
    fn = str(tmp_path / 'wf.h5')
    wf.store_hdf5(fn)
    wf2 = wpg.Wavefront()
    wf2.load_hdf5(fn)
    assert np.any(np.array(wf._srwl_wf.arMomX))
    for name in ('arMomX', 'arMomY', 'arElecPropMatr'):
        np.testing.assert_array_equal(getattr(wf2._srwl_wf, name), getattr(wf._srwl_wf, name))
    assert 'srw' not in wf2.custom_fields
    for w in (wf, wf2):
        bl = wpg.Beamline()
        bl.append(Drift(50.), Use_PP(semi_analytical_treatment=1))
        bl.propagate(w)
    assert wf2.get_limits() == wf.get_limits()
    np.testing.assert_array_equal(wf2.data.arrEhor, wf.data.arrEhor)


def test_hdf5_without_srw_moments(tmp_path):
    """Files written before the moments were stored are read with zero moments, also into a used wavefront."""
    import h5py
    import wpg
    wf = _wf(nx=20, nz=3)
    fn = str(tmp_path / 'wf.h5')
    wf.store_hdf5(fn)
    with h5py.File(fn, 'r+') as f:
        del f['srw']
    assert np.any(np.array(wf._srwl_wf.arElecPropMatr))
    wf.load_hdf5(fn)
    s = wf._srwl_wf
    assert len(s.arMomX) == len(s.arMomY) == 11 * 3 and len(s.arElecPropMatr) == 20
    assert not np.any(np.array(s.arMomX)) and not np.any(np.array(s.arElecPropMatr))
    new = wpg.Wavefront()
    new.load_hdf5(fn)
    np.testing.assert_array_equal(new.data.arrEhor, wf.data.arrEhor)


# ------------------------------------------------------------- 17. get_limits

def test_get_limits_silent(capsys):
    """core.md 17: get_limits() printed 'R-space' on every call."""
    wf = _wf(nx=20, nz=3)
    wf.get_limits()
    assert capsys.readouterr().out == ''


# ------------------------------------------- Beamline: Screen, unknown elements, nested drifts

def test_beamline_screen_stores_wavefront(tmp_path):
    """Screen in a Beamline was dropped: its resizing was applied, the file was not written."""
    import wpg
    from wpg.optical_elements import Drift, Screen, Use_PP
    fn = tmp_path / 'screen.h5'
    wf = _wf(nx=64, nz=3)
    bl = wpg.Beamline()
    bl.append(Drift(5.), Use_PP())
    bl.append(Screen(str(fn)), Use_PP(zoom=2.))
    bl.append(Drift(5.), Use_PP())
    assert 'Screen' in str(bl)
    bl.propagate(wf)
    assert fn.is_file()
    stored = wpg.Wavefront()
    stored.load_hdf5(str(fn))
    assert stored.params.Mesh.zCoord == pytest.approx(D2WAIST + 5.)  # stored before the 2nd drift
    assert stored.params.Mesh.nx == 128  # after the resizing of the Screen
    assert wf.params.Mesh.zCoord == pytest.approx(D2WAIST + 10.)


def test_beamline_crop_removes_screen(tmp_path):
    """crop_beamline after the element before a Screen removes the Screen with its resizing."""
    import wpg
    from wpg.optical_elements import Drift, Screen, Use_PP
    d1 = Drift(5.)
    d1.name = 'd1'
    bl = wpg.Beamline()
    bl.append(d1, Use_PP())
    bl.append(Screen(str(tmp_path / 'screen.h5')), Use_PP(zoom=2.))
    bl.crop_beamline('d1')
    assert 'screen' not in bl.propagation_options[0]
    bl.propagate(_wf(nx=64, nz=3))
    assert not (tmp_path / 'screen.h5').exists()


@pytest.mark.parametrize('element', [None, 'drift', object(), [1]])
def test_beamline_rejects_unknown_element(element):
    """An element that is neither SRWLOpt nor Empty was dropped silently with its parameters."""
    import wpg
    from wpg.optical_elements import Use_PP
    bl = wpg.Beamline()
    with pytest.raises(TypeError, match='Optical element'):
        bl.append(element, Use_PP())
    assert bl.propagation_options == [{'optical_elements': [], 'propagation_parameters': []}]


def test_beamline_empty_list_is_resizing():
    """[] is still accepted as a resizing element (old form of Empty)."""
    import wpg
    from wpg.optical_elements import Drift, Use_PP
    bl = wpg.Beamline()
    bl.append(Drift(1.), Use_PP())
    bl.append([], Use_PP(zoom=2.))
    assert len(bl.propagation_options[0]['propagation_parameters']) == 2


def test_beamline_nested_container_drift_zcoord():
    """A drift inside a nested SRWLOptC propagated the field but did not shift zCoord."""
    import wpg
    from srwpy import srwlib
    from wpg.optical_elements import Drift, Use_PP
    pp = Use_PP().get_srw_pp()
    inner = srwlib.SRWLOptC([Drift(2.), srwlib.SRWLOptC([Drift(3.)], [pp])], [pp, pp])
    from srwpy.srwlib import srwl
    wf_nested, wf_flat = _wf(nx=64, nz=3), _wf(nx=64, nz=3)
    for w in (wf_nested, wf_flat):
        srwl.SetRepresElecField(w._srwl_wf, 'f')
    bl = wpg.Beamline()
    bl.append(inner, Use_PP())
    bl.propagate(wf_nested)
    bl = wpg.Beamline()
    bl.append(Drift(5.), Use_PP())
    bl.propagate(wf_flat)
    assert wf_nested.params.Mesh.zCoord == pytest.approx(D2WAIST + 5.)
    np.testing.assert_allclose(wf_nested.get_intensity(), wf_flat.get_intensity(),
                               rtol=0, atol=1e-6 * wf_flat.get_intensity().max())


def test_drift_length_interferometer():
    """SRWLOptI: zCoord follows the branch the recombined mesh is taken from, warning if they differ."""
    from srwpy import srwlib
    from wpg.beamline import _drift_length
    from wpg.optical_elements import Drift, Use_PP
    if not hasattr(srwlib, 'SRWLOptI'):
        pytest.skip('SRWLOptI is absent in this srwpy')
    pp = Use_PP().get_srw_pp()
    br = [srwlib.SRWLOptC([Drift(2.)], [pp]), srwlib.SRWLOptC([Drift(3.)], [pp])]
    with pytest.warns(UserWarning, match='branches differ'):
        assert _drift_length(srwlib.SRWLOptI(br, [1, 1, 1])) == 3.
    same = [srwlib.SRWLOptC([Drift(2.)], [pp]), srwlib.SRWLOptC([Drift(2.)], [pp])]
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert _drift_length(srwlib.SRWLOptI(same, [0, 1, 1])) == 2.


def test_beamline_warns_time_domain():
    """Propagation in the time domain gives noise in SRW: Beamline.propagate warns."""
    import wpg
    from srwpy.srwlib import srwl
    from wpg.optical_elements import Drift, Use_PP
    bl = wpg.Beamline()
    bl.append(Drift(5.), Use_PP())
    wf = _wf(nx=32, nz=3)
    with pytest.warns(UserWarning, match='time domain'):
        bl.propagate(wf)
    wf = _wf(nx=32, nz=3)
    srwl.SetRepresElecField(wf._srwl_wf, 'f')
    with warnings.catch_warnings():
        warnings.simplefilter('error', UserWarning)
        bl.propagate(wf)


def test_odd_slices_warn_and_srw_spectrum_wrong():
    """SRW converts time <-> frequency wrongly for an odd number of slices: 1 fs Gaussian pulse,
    spectrum FWHM 4.06 eV instead of 1.57 eV at 31 slices; set_electric_field_representation warns."""
    import wpg
    from wpg.generators import build_gauss_wavefront
    hbar = 0.6582119569  # eV fs

    def fwhm(ns):
        w = wpg.Wavefront(build_gauss_wavefront(11, 11, ns, 9.0, -1e-4, 1e-4, -1e-4, 1e-4, 1e-15 / 2.3548,
                                                20e-6, 20e-6, 0.0, pulseRange=12))
        m = w.params.Mesh
        t = np.linspace(m.sliceMin, m.sliceMax, m.nSlices) * 1e15
        a = w.data.arrEhor[5, 5]
        s_np = np.abs(np.fft.fft(a[:, 0] + 1j * a[:, 1])) ** 2
        om = np.fft.fftfreq(ns, t[1] - t[0]) * 2 * np.pi * hbar
        w.set_electric_field_representation('f')
        a = w.data.arrEhor[5, 5]
        m = w.params.Mesh
        en = np.linspace(m.sliceMin, m.sliceMax, m.nSlices)
        res = []
        for x, s in ((om, s_np), (en, a[:, 0] ** 2 + a[:, 1] ** 2)):
            o = np.argsort(x)
            sel = np.nonzero(s[o] > 0.5 * s.max())[0]
            res.append(x[o][sel[-1]] - x[o][sel[0]])
        return res

    with warnings.catch_warnings():
        warnings.simplefilter('error', UserWarning)
        f_np, f_srw = fwhm(32)
    assert abs(f_srw - f_np) < 1e-6
    with pytest.warns(UserWarning, match='odd'):
        f_np, f_srw = fwhm(31)
    assert f_srw > 2 * f_np  # documents the SRW behaviour the warning is about


def test_beamline_warns_odd_grid():
    """SRW drift without resizing on an odd grid returns a wrong field: Beamline.propagate warns."""
    import wpg
    from srwpy.srwlib import srwl
    from wpg.optical_elements import Drift, Use_PP
    bl = wpg.Beamline()
    bl.append(Drift(5.), Use_PP())
    for nx, odd in ((33, True), (32, False)):
        wf = _wf(nx=nx, nz=2)
        srwl.SetRepresElecField(wf._srwl_wf, 'f')
        if odd:
            with pytest.warns(UserWarning, match='odd number of points'):
                bl.propagate(wf)
        else:
            with warnings.catch_warnings():
                warnings.simplefilter('error', UserWarning)
                bl.propagate(wf)


def test_is_focusing():
    """Elements that change the wavefront radius, also inside nested containers."""
    from srwpy import srwlib
    from wpg.beamline import _is_focusing
    assert _is_focusing(srwlib.SRWLOptL(10., 10.))
    assert _is_focusing(srwlib.SRWLOptC([srwlib.SRWLOptD(1.), srwlib.SRWLOptL(10., 1e23)], [[0] * 12] * 2))
    assert _is_focusing(srwlib.SRWLOptT(_Fx=5., _Fy=1e23))
    assert not _is_focusing(srwlib.SRWLOptT())
    assert not _is_focusing(srwlib.SRWLOptD(1.))
    assert not _is_focusing(srwlib.SRWLOptA('r', 'a', 1e-3, 1e-3))
    assert not _is_focusing(srwlib.SRWLOptMirPl(_size_tang=0.1, _size_sag=0.01, _nvx=0, _nvy=1, _nvz=-1e-3,
                                                _tvx=0, _tvy=1e-3))


def test_srw_radius_check_and_warning(monkeypatch):
    """ochubar/SRW#72: SRW 4.1.1, 4.2.1 and builds without OpenMP keep a wrong radius after a lens for several
    slices. Beamline.propagate warns only for several slices and a focusing element, if the check fails."""
    import wpg
    import wpg.beamline as wb
    from srwpy import srwlib
    from wpg.optical_elements import Drift, Use_PP
    assert wb.srw_radius_ok() in (True, False)  # runs on any SRW
    lens = wpg.Beamline()
    lens.append(srwlib.SRWLOptL(30., 30.), Use_PP())
    drift = wpg.Beamline()
    drift.append(Drift(1.), Use_PP())

    def pulse(nz):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')     # nz=1: monochromatic wavefront
            wf = _wf(nx=32, nz=nz)
            if wf.params.wDomain == 'time':
                wf.set_electric_field_representation('f')
        return wf

    waves = [pulse(2) for _ in range(3)] + [pulse(1)]
    monkeypatch.setattr(wb, 'srw_radius_ok', lambda: False)
    with pytest.warns(UserWarning, match='issues/72'):
        lens.propagate(waves[0])
    with warnings.catch_warnings():
        warnings.simplefilter('error', UserWarning)
        drift.propagate(waves[1])               # no focusing element
        lens.propagate(waves[3])                # a single slice is not affected
        monkeypatch.setattr(wb, 'srw_radius_ok', lambda: True)
        lens.propagate(waves[2])
