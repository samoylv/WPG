:mod:`wpg.kirchhoff` module
---------------------------

Point-to-point propagation by direct summation of the paraxial Fresnel-Kirchhoff integral, slice by
slice, onto an arbitrary output mesh. Useful for short distances (centimetres to metres), where the FFT
propagators need large padding, and as an independent check of SRW drifts.

.. code-block:: python

    import numpy as np
    from wpg.kirchhoff import propagate_wavefront

    x_out = np.linspace(-1.2e-3, 1.2e-3, 401)
    wfr2 = propagate_wavefront(wfr, 0.5, x_out, x_out)   # new Wavefront 0.5 m downstream

By default the field between the input points is continued as a band-limited function (sinc), the
same assumption as in the FFT propagators, and the wavefront curvature kept by SRW is removed and
integrated analytically only if it makes the field smoother (``radius='auto'``).

Checks (laptop i7-14700HX, NumPy):

- Gaussian beam, 9 keV, 20 um RMS waist, 201 points over +-6 sigma: intensity error against the analytic
  beam below 1e-6 of the maximum at 5 cm and 1 m, 5e-5 at 10 Rayleigh lengths (365 m); power conserved
  to 1e-5. A plain sum over the points of the same mesh is wrong by 100-1000 % below 1 m, because the
  kernel phase changes by more than pi between neighbouring input points.
- The brightest frequency slice of a SACLA SASE pulse (201 x 201 points): intensity within 3e-5 of the
  maximum of an SRW drift with the window doubled and no resampling, at 1 m. SRW with resampling x3
  differs from both by 3 %: the mesh does not resolve this field (phase steps of 1.3 rad between
  neighbouring points), so the result depends on how the field is continued between the points.
- Time: 0.12 s per slice of 1001 x 1001 points in the time domain (kernels shared by all slices),
  0.4 s per slice in the frequency domain (kernels for every photon energy); a SACLA pulse of
  201 x 201 x 2662 points to 1 m in 9 s.

.. automodule:: wpg.kirchhoff
    :members:
