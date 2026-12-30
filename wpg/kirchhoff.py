"""Point-to-point propagation of a wavefront by direct Fresnel-Kirchhoff summation (paraxial).

The field in every point of an output mesh at distance z is the sum of the contributions of all
points of the input mesh, with the paraxial (Fresnel) kernel

    E2(x2, y2) = 1/(i*lambda*z) * sum E1(x1, y1) * exp(i*pi*((x2 - x1)**2 + (y2 - y1)**2) / (lambda*z)) dx dy.

The kernel is separable, so the 2D sum is two matrix products: E2 = Ky @ E1 @ Kx.T. The cost of one
slice is O(n**3) instead of O(n**4) of the naive double sum, and the output mesh is arbitrary
(its own size, step and offset). There is no FFT, so no periodic wrap-around of the field.

Phase handling (the noise of a naive point sum comes from the phase of the kernel and of the field
changing by more than ~1 rad between neighbouring input points):

1. The input field between the points is continued as a band-limited function (sum of sinc functions,
   default, the same assumption as in the FFT propagators of SRW), piecewise linearly or constant over
   each pixel, and the kernel is integrated with it analytically (Fresnel integrals). A point sum
   would need an input step below lambda*z/(2*X) (X - distance between input and output points), that
   is a few nm for z of centimetres. The integrated kernel has no such limit: the input step only has
   to resolve the field.
2. The quadratic phase of the input wavefront, exp(i*pi*x**2/(lambda*R)) with the wavefront radius
   R from SRW (Rx, Ry), is removed before the sum and integrated analytically together with the
   kernel, if this makes the field smoother (radius='auto'). A converging or diverging beam is then
   sampled by its slowly varying amplitude.
3. The constant phase exp(i*k*z) is dropped, as in SRW (absolute optical path is not tracked).

Sign convention is the one of SRW: a diverging beam (R > 0) has the phase +pi*x**2/(lambda*R).

Use propagate_slice for one 2D complex field and propagate_wavefront for a WPG Wavefront (all
slices, time or frequency domain).
"""
import copy
import warnings

import numpy as np
from scipy.special import fresnel

import srwpy.srwlib as srwlib

from wpg.wavefront import Wavefront

__all__ = ['kernel_1d', 'propagate_slice', 'propagate_wavefront']

_HC = 1.23984198e-6  # h*c [eV*m]


def _is_flat(radius):
    """True if the wavefront radius means 'no curvature' (0 and inf are both used in SRW)."""
    return radius is None or radius == 0 or not np.isfinite(radius) or abs(radius) > 1e23


def _chirp_integral(a, u0, u1):
    """Integral of exp(i*pi*a*u**2) du from u0 to u1 (arrays), a real scalar [1/m**2]."""
    if a == 0:
        return (u1 - u0).astype(complex)
    s = np.sqrt(2 * abs(a))
    s1, c1 = fresnel(s * u1)
    s0, c0 = fresnel(s * u0)
    res = ((c1 - c0) + 1j * (s1 - s0)) / s
    return res if a > 0 else res.conj()


def _chirp_moment(a, u0, u1):
    """Integral of u*exp(i*pi*a*u**2) du from u0 to u1, a != 0."""
    return (np.exp(1j * np.pi * a * u1 ** 2) - np.exp(1j * np.pi * a * u0 ** 2)) / (2j * np.pi * a)


def kernel_1d(x_in, x_out, wavelength, z, radius=None, interp='sinc'):
    """Matrix of the 1D paraxial Fresnel kernel integrated over the input pixels.

    :param x_in: input points [m], uniform grid
    :param x_out: output points [m], any grid
    :param wavelength: wavelength [m]
    :param z: propagation distance [m], may be negative
    :param radius: radius of the input wavefront curvature [m] (SRW Rx or Ry); its phase
        exp(i*pi*x**2/(wavelength*radius)) is assumed removed from the input field (see propagate_slice)
    :param interp: how the input field (without curvature) is continued between the points:
        'sinc' - band-limited, sum of sinc functions (default; the assumption of FFT propagators),
        'linear' - piecewise linear, 'constant' - constant over each pixel
    :return: complex matrix K (len(x_out), len(x_in)); E_out = K @ A_in, where A_in is the input field
        without the curvature phase
    """
    if interp == 'linear':
        return _kernel_1d_linear(x_in, x_out, wavelength, z, radius)
    if interp == 'sinc':
        return _kernel_1d_sinc(x_in, x_out, wavelength, z, radius)
    if interp != 'constant':
        raise ValueError(f"kernel_1d: interp must be 'sinc', 'linear' or 'constant', got {interp!r}")
    x_in = np.asarray(x_in, dtype=float)
    x_out = np.asarray(x_out, dtype=float)
    if z == 0:
        raise ValueError('kernel_1d: z = 0, nothing to propagate')
    d = (x_in[-1] - x_in[0]) / (len(x_in) - 1) if len(x_in) > 1 else 1.0
    inv_r = 0.0 if _is_flat(radius) else 1.0 / radius
    # exponent i*pi*[(x2 - x)**2/(lam*z) + x**2/(lam*R)] = i*pi*a*(x - x0)**2 + i*pi*x2**2/(lam*(z + R))
    a = (1.0 / z + inv_r) / wavelength
    norm = 1.0 / np.sqrt(1j * wavelength * z + 0j)
    lo = x_in[None, :] - d / 2
    hi = x_in[None, :] + d / 2
    x2 = x_out[:, None]
    xmax = max(np.abs(x_in).max() + d, np.abs(x_out).max())
    if abs(np.pi * a) * xmax ** 2 < 1e-6:
        # Output plane at the focus of the input wave (z = -R): the quadratic term vanishes and the
        # pixel integral of the linear phase exp(-2i*pi*x*x2/(lam*z)) is a sinc.
        b = -2 * np.pi * x2 / (wavelength * z)
        with np.errstate(invalid='ignore', divide='ignore'):
            pix = np.where(np.abs(b) * d < 1e-12, hi - lo,
                           (np.exp(1j * b * hi) - np.exp(1j * b * lo)) / (1j * b))
        return norm * np.exp(1j * np.pi * x2 ** 2 / (wavelength * z)) * pix
    x0 = x2 / (wavelength * z * a)
    # residual phase pi*x2**2/(lam*z)*(1 - 1/(lam*z*a)) = pi*x2**2/(lam*(z + R)), written without cancellation
    resid = np.pi * x2 ** 2 * inv_r / (wavelength * (1.0 + z * inv_r)) if inv_r else 0.0
    return norm * np.exp(1j * resid) * _chirp_integral(a, lo - x0, hi - x0)


def _kernel_1d_linear(x_in, x_out, wavelength, z, radius):
    """kernel_1d for the field continued piecewise linearly between the input points (tent basis)."""
    x_in = np.asarray(x_in, dtype=float)
    x_out = np.asarray(x_out, dtype=float)
    if z == 0:
        raise ValueError('kernel_1d: z = 0, nothing to propagate')
    if len(x_in) < 2:
        return kernel_1d(x_in, x_out, wavelength, z, radius, interp='constant')
    d = (x_in[-1] - x_in[0]) / (len(x_in) - 1)
    inv_r = 0.0 if _is_flat(radius) else 1.0 / radius
    a = (1.0 / z + inv_r) / wavelength
    xmax = max(np.abs(x_in).max() + d, np.abs(x_out).max())
    if abs(np.pi * a) * xmax ** 2 < 1e-6:
        # focus of the input wave in the output plane: rare case, constant pixels are enough
        return kernel_1d(x_in, x_out, wavelength, z, radius, interp='constant')
    norm = 1.0 / np.sqrt(1j * wavelength * z + 0j)
    x2 = x_out[:, None]
    x0 = x2 / (wavelength * z * a)
    resid = np.pi * x2 ** 2 * inv_r / (wavelength * (1.0 + z * inv_r)) if inv_r else 0.0
    xj = x_in[None, :]
    # tent of point j: (x - xj + d)/d on [xj - d, xj], (xj + d - x)/d on [xj, xj + d]; u = x - x0
    ul, uc, ur = xj - d - x0, xj - x0, xj + d - x0
    f_left, f_right = _chirp_integral(a, ul, uc), _chirp_integral(a, uc, ur)
    m_left, m_right = _chirp_moment(a, ul, uc), _chirp_moment(a, uc, ur)
    # x - xj = u - uc, so (x - xj + d)/d = (u - uc + d)/d and (xj + d - x)/d = (uc + d - u)/d
    val = ((d - uc) * f_left + m_left + (uc + d) * f_right - m_right) / d
    return norm * np.exp(1j * resid) * val


def _kernel_1d_sinc(x_in, x_out, wavelength, z, radius):
    """kernel_1d for the band-limited (Whittaker-Shannon, sinc) continuation of the input field.

    The field between the points is sum A_j*sinc((x - x_j)/d), with spatial frequencies |f| < 1/(2d), the
    same assumption as in the FFT propagators. The integral of sinc((x - x_j)/d)*exp(i*pi*a*(x - x0)**2)
    is written in the Fourier domain: d/sqrt(-i*a) * int_{-B}^{B} exp(-i*pi*f**2/a + 2i*pi*f*D) df,
    D = x0 - x_j, B = 1/(2d), a Fresnel integral after completing the square.
    """
    x_in = np.asarray(x_in, dtype=float)
    x_out = np.asarray(x_out, dtype=float)
    if z == 0:
        raise ValueError('kernel_1d: z = 0, nothing to propagate')
    if len(x_in) < 2:
        return kernel_1d(x_in, x_out, wavelength, z, radius, interp='constant')
    d = (x_in[-1] - x_in[0]) / (len(x_in) - 1)
    inv_r = 0.0 if _is_flat(radius) else 1.0 / radius
    a = (1.0 / z + inv_r) / wavelength
    xmax = max(np.abs(x_in).max() + d, np.abs(x_out).max())
    if abs(np.pi * a) * xmax ** 2 < 1e-6:
        return kernel_1d(x_in, x_out, wavelength, z, radius, interp='constant')
    norm = 1.0 / np.sqrt(1j * wavelength * z + 0j)
    x2 = x_out[:, None]
    x0 = x2 / (wavelength * z * a)
    resid = np.pi * x2 ** 2 * inv_r / (wavelength * (1.0 + z * inv_r)) if inv_r else 0.0
    dd = x0 - x_in[None, :]
    b = 0.5 / d
    # -i*pi*f**2/a + 2i*pi*f*D = -i*pi/a*(f - a*D)**2 + i*pi*a*D**2
    val = (d / np.sqrt(-1j * a + 0j)) * np.exp(1j * np.pi * a * dd ** 2) * \
        _chirp_integral(-1.0 / a, -b - a * dd, b - a * dd)
    return norm * np.exp(1j * resid) * val


def propagate_slice(field, x_in, y_in, x_out, y_out, wavelength, z, rx=None, ry=None, kx=None, ky=None,
                    interp='sinc'):
    """Propagate 2D (or a stack of 2D) complex fields by the direct Fresnel-Kirchhoff sum.

    :param field: complex array (ny, nx) or (ny, nx, nslices) on the input mesh, SRW layout (y first)
    :param x_in, y_in: input pixel centres [m]
    :param x_out, y_out: output points [m]
    :param wavelength: wavelength [m] (one for all slices of the stack)
    :param z: distance [m]
    :param rx, ry: wavefront radii of the input field [m] (SRW Rx, Ry); None or 0 - flat
    :param kx, ky: precomputed kernel_1d matrices (to reuse for many slices)
    :param interp: continuation of the input field between the points, see kernel_1d
    :return: complex array (len(y_out), len(x_out)[, nslices])
    """
    x_in, y_in = np.asarray(x_in, float), np.asarray(y_in, float)
    if kx is None:
        kx = kernel_1d(x_in, x_out, wavelength, z, rx, interp)
    if ky is None:
        ky = kernel_1d(y_in, y_out, wavelength, z, ry, interp)
    amp = np.asarray(field, dtype=complex)
    # remove the curvature phase of the input wave: it is integrated analytically in the kernels
    if not _is_flat(rx):
        cx = np.exp(-1j * np.pi * x_in ** 2 / (wavelength * rx))
        amp = amp * (cx[None, :, None] if amp.ndim == 3 else cx[None, :])
    if not _is_flat(ry):
        cy = np.exp(-1j * np.pi * y_in ** 2 / (wavelength * ry))
        amp = amp * (cy[:, None, None] if amp.ndim == 3 else cy[:, None])
    tmp = np.tensordot(ky, amp, axes=(1, 0))           # (ny_out, nx_in[, ns])
    out = np.tensordot(tmp, kx, axes=(1, 1))           # (ny_out[, ns], nx_out)
    return np.moveaxis(out, -1, 1) if out.ndim == 3 else out


def _complex_field(arr4):
    """(ny, nx, ns, 2) float array of SRW (Re, Im) to complex (ny, nx, ns)."""
    return arr4[..., 0].astype(np.float64) + 1j * arr4[..., 1].astype(np.float64)


def _phase_steps_xy(amp, x, y, wavelength, rx, ry):
    """Largest phase steps [rad] between neighbouring points along x and along y of a 2D field after
    removing the curvature phase, over the points with intensity above 1e-2 of the maximum (99.9
    percentile, so that isolated zeros of a speckle field do not count)."""
    a = np.asarray(amp, dtype=complex)
    if not _is_flat(rx):
        a = a * np.exp(-1j * np.pi * x ** 2 / (wavelength * rx))[None, :]
    if not _is_flat(ry):
        a = a * np.exp(-1j * np.pi * y ** 2 / (wavelength * ry))[:, None]
    i = np.abs(a) ** 2
    thr = 1e-2 * i.max()
    res = []
    for d0, d1, ok in ((a[:, 1:], a[:, :-1], (i[:, 1:] > thr) & (i[:, :-1] > thr)),
                       (a[1:, :], a[:-1, :], (i[1:, :] > thr) & (i[:-1, :] > thr))):
        res.append(float(np.percentile(np.abs(np.angle(d0[ok] * np.conj(d1[ok]))), 99.9)) if ok.any() else 0.0)
    return tuple(res)


def _max_phase_step(amp, x, y, wavelength, rx, ry):
    """Largest of the phase steps along x and y, see _phase_steps_xy."""
    return max(_phase_steps_xy(amp, x, y, wavelength, rx, ry))


def propagate_wavefront(wfr, z, x_out=None, y_out=None, slices_per_batch=64, interp='sinc', radius='auto',
                        check_sampling=True):
    """Propagate a WPG wavefront over distance z by the direct Fresnel-Kirchhoff sum, slice by slice.

    The wavefront must be in the coordinate representation (wSpace 'R-space'). In the frequency
    domain every slice is propagated with its own photon energy. In the time domain every time slice
    is propagated with the average photon energy (avgPhotEn). This neglects the change of diffraction
    over the bandwidth (relative error of the beam size ~ bandwidth); for an exact result convert the
    pulse to the frequency domain first (wfr.set_electric_field_representation('f')).
    Note that SRW itself propagates correctly only in the frequency domain (see wpg.beamline).

    :param wfr: wpg.Wavefront
    :param z: distance [m], may be negative
    :param x_out: output horizontal points [m], uniform grid; default - the input mesh
    :param y_out: output vertical points [m], uniform grid; default - the input mesh
    :param slices_per_batch: number of slices summed at once (memory: about 3 * 16 bytes * nx * ny * batch)
    :param interp: continuation of the input field between the points, see kernel_1d. 'sinc' (default)
        assumes a band-limited field, as the FFT propagators of SRW do.
    :param radius: curvature removed from the field before the sum and integrated analytically:
        'auto' (default) - the radius Rx (Ry) kept by SRW, if removing it makes the phase steps between
        neighbouring points along x (y) smaller in the brightest slice, otherwise none;
        'srw' - Rx, Ry of SRW; None - no curvature; (rx, ry) - given radii [m].
        A wrong radius adds a fast phase instead of removing one (wpg.sampling.set_radius_from_field
        sets the radius from the field).
    :param check_sampling: warn if the field without the curvature changes its phase by more than 0.5 rad
        between neighbouring points (in the brightest slice). The field is then not resolved by the mesh,
        and the result depends on how it is continued between the points: for a SACLA pulse with steps of
        1.3 rad 'sinc' and 'linear' differed by 2-3 % of the maximum intensity, and so did SRW with and
        without resampling.
    :return: new wpg.Wavefront at zStart + z on the output mesh; the input wavefront is not changed
    """
    p = wfr.params
    m = p.Mesh
    if p.wSpace != 'R-space':
        raise ValueError('propagate_wavefront: the wavefront must be in R-space (coordinates), '
                         f'got {p.wSpace}')
    x_in = np.linspace(m.xMin, m.xMax, m.nx)
    y_in = np.linspace(m.yMin, m.yMax, m.ny)
    x_out = x_in if x_out is None else np.asarray(x_out, float)
    y_out = y_in if y_out is None else np.asarray(y_out, float)
    for name, ax in (('x_out', x_out), ('y_out', y_out)):
        if len(ax) > 2 and not np.allclose(np.diff(ax), ax[1] - ax[0], rtol=1e-9, atol=0):
            raise ValueError(f'propagate_wavefront: {name} must be a uniform grid (SRW mesh)')
    ns = m.nSlices
    src = wfr._srwl_wf
    time_domain = p.wDomain == 'time'
    if time_domain and not src.avgPhotEn > 0:
        raise ValueError('propagate_wavefront: time-domain wavefront without avgPhotEn (photon energy)')
    if time_domain:
        energies = np.full(ns, src.avgPhotEn)
    else:
        energies = np.linspace(src.mesh.eStart, src.mesh.eFin, ns) if ns > 1 else np.array([src.mesh.eStart])

    pols = [pol for pol in ('arrEhor', 'arrEver') if np.any(getattr(wfr.data, pol))]
    bright = None
    if pols and (check_sampling or radius == 'auto'):
        arr = getattr(wfr.data, pols[0])
        inten = arr[..., 0].astype(np.float64) ** 2 + arr[..., 1].astype(np.float64) ** 2
        kb = int(np.argmax(inten.sum(axis=(0, 1))))
        del inten
        bright = (kb, _complex_field(arr[:, :, kb, :]), _HC / energies[kb])

    if isinstance(radius, str):
        if radius not in ('auto', 'srw'):
            raise ValueError(f"propagate_wavefront: radius must be 'auto', 'srw', None or (rx, ry), got {radius!r}")
        rx, ry = src.Rx, src.Ry
        if radius == 'auto' and bright is not None:
            kb, eb, lb = bright
            sx0, sy0 = _phase_steps_xy(eb, x_in, y_in, lb, None, None)
            sx1, sy1 = _phase_steps_xy(eb, x_in, y_in, lb, rx, ry)
            rx = rx if sx1 < sx0 else None
            ry = ry if sy1 < sy0 else None
    elif radius is None:
        rx = ry = None
    else:
        rx, ry = radius

    if check_sampling and bright is not None:
        kb, eb, lb = bright
        step = _max_phase_step(eb, x_in, y_in, lb, rx, ry)
        if step > 0.5:
            warnings.warn(f'propagate_wavefront: the field (slice {kb}) changes its phase by up to {step:.2f} rad '
                          f'between neighbouring points (curvature removed: Rx={rx}, Ry={ry}). The mesh does not '
                          'resolve the field, and the result depends on its continuation between the points '
                          '(interp) by a percent or more. Refine the input mesh or check the radius.',
                          UserWarning)
    bright = None

    # output SRW wavefront: same parameters, new mesh and position
    new = srwlib.SRWLWfr()
    for attr in ('numTypeElFld', 'unitElFld', 'presCA', 'presFT', 'avgPhotEn', 'dRx', 'dRy', 'xc', 'yc'):
        if hasattr(src, attr):
            setattr(new, attr, copy.copy(getattr(src, attr)))
    new.partBeam = src.partBeam
    new.allocate(ns, len(x_out), len(y_out))
    new.mesh.eStart, new.mesh.eFin = src.mesh.eStart, src.mesh.eFin
    new.mesh.xStart, new.mesh.xFin = float(x_out[0]), float(x_out[-1])
    new.mesh.yStart, new.mesh.yFin = float(y_out[0]), float(y_out[-1])
    new.mesh.zStart = src.mesh.zStart + z
    new.Rx = src.Rx + z if not _is_flat(src.Rx) else src.Rx
    new.Ry = src.Ry + z if not _is_flat(src.Ry) else src.Ry
    out = Wavefront(new)

    for pol in pols:
        arr = getattr(wfr.data, pol)
        res = np.zeros((len(y_out), len(x_out), ns, 2), dtype=np.float32)
        kernels = None
        for i0 in range(0, ns, slices_per_batch):
            i1 = min(ns, i0 + slices_per_batch)
            block = _complex_field(arr[:, :, i0:i1, :])
            if time_domain:
                if kernels is None:
                    lam = _HC / energies[0]
                    kernels = (lam, kernel_1d(x_in, x_out, lam, z, rx, interp),
                               kernel_1d(y_in, y_out, lam, z, ry, interp))
                lam, kx, ky = kernels
                e2 = propagate_slice(block, x_in, y_in, x_out, y_out, lam, z, rx, ry, kx, ky)
            else:
                e2 = np.empty((len(y_out), len(x_out), i1 - i0), dtype=complex)
                for j, ie in enumerate(range(i0, i1)):
                    lam = _HC / energies[ie]
                    e2[:, :, j] = propagate_slice(block[:, :, j], x_in, y_in, x_out, y_out, lam, z, rx, ry,
                                                  interp=interp)
            res[:, :, i0:i1, 0] = e2.real
            res[:, :, i0:i1, 1] = e2.imag
        setattr(out.data, pol, res)
    out._allocate_srw_moments()
    return out
