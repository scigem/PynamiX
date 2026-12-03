r"""Species-resolved velocimetry from a pair of radiographs.

A rigid translation by :math:`\bm u` between two frames multiplies every Fourier
component by a pure phase, so the cross-spectrum

.. math:: C(\bm q) = \tilde X_2(\bm q)\,\tilde X_1^*(\bm q) = |\tilde X|^2 e^{-\ii\bm q\cdot\bm u}

carries the displacement in its phase and nothing else.  That is standard phase
correlation.  The useful observation for a *mixture* is that the projected field
is a sum over species, and the projection is linear, so

.. math::
    C(\bm q) = \sum_a w_a(q)\,e^{-\ii\bm q\cdot\bm u_a},
    \qquad w_a(q) = H\,\phi_a v_a F^2(q a_a)\,S_{aa}(q),

with the *same* weights that appear in the spectral density.  Because the two
species have different form factors and different structure-factor peaks, the
weights have genuinely different ``q`` dependence, and a fit over the whole
spectrum recovers both displacements at once.

This separates species without tracking a single particle, and without the two
spectral rings needing to be individually resolvable: the peak-fraction
heuristic reads two peak *heights* and fails once the rings merge below
``R ~ 2``, whereas this fit uses the whole spectral shape.

Phase wrapping sets the working range.  The model is written in terms of
``exp(-i q.u)``, so wrapping is represented exactly rather than needing to be
unwrapped, but the optimiser can find a wrong branch when ``q_max |u| > pi``.
:func:`phase_correlation_shift` supplies a starting point good to a fraction of
a pixel, and :func:`max_unambiguous_shift` reports the limit.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .units import form_factor, sphere_volume

__all__ = [
    "cross_spectrum",
    "welch_cross_spectrum",
    "phase_correlation_shift",
    "max_unambiguous_shift",
    "suggest_band",
    "species_weights",
    "fit_displacement",
    "fit_species_displacements",
    "fit_species_displacements_ml",
    "SpeciesVelocity",
    "SpeciesVelocityML",
]


# --------------------------------------------------------------------------
# synthesising a moving packing
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class CrossSpectrum:
    qx: np.ndarray
    qy: np.ndarray
    C: np.ndarray  # complex, unshifted FFT order
    p: float

    def qmag(self) -> np.ndarray:
        return np.hypot(self.qy[:, None], self.qx[None, :])

    @property
    def q_nyquist(self) -> float:
        return np.pi / self.p


def cross_spectrum(
    X1: np.ndarray, X2: np.ndarray, p: float, window: str = "boxcar", alpha: float = 0.25
) -> CrossSpectrum:
    """``C(q) = FFT(X2) conj(FFT(X1))`` with the window-weighted means removed."""
    from .psd import _window2d

    X1 = np.asarray(X1, dtype=float)
    X2 = np.asarray(X2, dtype=float)
    if X1.shape != X2.shape:
        raise ValueError("frames must have the same shape")
    W = _window2d(X1.shape, window, alpha)
    sw = W.sum()
    f1 = np.fft.fft2(W * (X1 - (W * X1).sum() / sw))
    f2 = np.fft.fft2(W * (X2 - (W * X2).sum() / sw))
    ny, nx = X1.shape
    return CrossSpectrum(
        qx=2.0 * np.pi * np.fft.fftfreq(nx, d=p),
        qy=2.0 * np.pi * np.fft.fftfreq(ny, d=p),
        C=f2 * np.conj(f1) * (p**2) / (W**2).sum(),
        p=p,
    )


def welch_cross_spectrum(
    X1: np.ndarray,
    X2: np.ndarray,
    p: float,
    roi: int = 256,
    overlap: float = 0.5,
    window: str = "boxcar",
    alpha: float = 0.25,
) -> CrossSpectrum:
    """Cross-spectrum averaged over tiled regions of interest.

    This averaging is not optional, it is what makes the species fit possible.
    The single-region cross-spectrum of one realisation is

    ``C = |Xs|^2 e^{-i ts} + |Xl|^2 e^{-i tl} + Xs Xl^* e^{-i ts} + Xl Xs^* e^{-i tl}``,

    in which the per-bin powers are chi^2 speckle rather than the smooth
    ensemble weights, and the two cross terms carry random phase.  A
    deterministic model of the *expectation* cannot fit that bin by bin -- it
    leaves a residual of order unity however good the displacements are.

    Averaging over regions estimates the expectation, in which the cross terms
    vanish and the powers tend to the smooth weights, while leaving the phase
    ``q.u`` untouched: it depends only on ``q``, which is common to every region.
    The cost is a coarser wavevector grid, ``2 pi / (roi * p)``.
    """
    from .psd import _window2d

    X1 = np.asarray(X1, dtype=float)
    X2 = np.asarray(X2, dtype=float)
    if X1.shape != X2.shape:
        raise ValueError("frames must have the same shape")
    ny, nx = X1.shape
    roi = min(roi, ny, nx)
    step = max(1, int(round(roi * (1.0 - overlap))))
    ys = list(range(0, ny - roi + 1, step)) or [0]
    xs = list(range(0, nx - roi + 1, step)) or [0]

    W = _window2d((roi, roi), window, alpha)
    sw = W.sum()
    # Normalised exactly as biphase.psd.periodogram, so that C and the PSD share
    # units and their ratio is a proper coherence.  Without this the two differ
    # by sum(W^2)/p^2 -- a factor of order 1e8 at these sizes -- which is silent
    # in any fit that carries a free amplitude, and wrong in anything that does
    # not.
    norm = (p**2) / (W**2).sum()
    acc = np.zeros((roi, roi), dtype=complex)
    n = 0
    for y0 in ys:
        for x0 in xs:
            a = X1[y0 : y0 + roi, x0 : x0 + roi]
            b = X2[y0 : y0 + roi, x0 : x0 + roi]
            fa = np.fft.fft2(W * (a - (W * a).sum() / sw))
            fb = np.fft.fft2(W * (b - (W * b).sum() / sw))
            acc += fb * np.conj(fa) * norm
            n += 1
    return CrossSpectrum(
        qx=2.0 * np.pi * np.fft.fftfreq(roi, d=p),
        qy=2.0 * np.pi * np.fft.fftfreq(roi, d=p),
        C=acc / n,
        p=p,
    )


def max_unambiguous_shift(q_max: float) -> float:
    """Largest ``|u|`` for which ``q.u < pi`` everywhere in the fit band.

    The limit is set by the top of the fitted band alone; the pixel pitch enters
    only through which ``q_max`` is reachable in the first place.
    """
    return float(np.pi / q_max)


def phase_correlation_shift(X1: np.ndarray, X2: np.ndarray, p: float) -> np.ndarray:
    """Coarse displacement from the phase-correlation peak, in length units.

    Returns ``u = (ux, uy)`` such that ``X2(x) ~ X1(x - u)``, where ``ux`` is
    along **axis 1** of the array (columns) and ``uy`` along axis 0 (rows).
    Every displacement in this module uses that order, so an image whose first
    array axis is the physical ``x`` will report its motion in ``uy``.

    Sub-pixel position is refined by a parabola through the peak and its two
    neighbours in each direction, which is enough to initialise the phase fit.
    """
    cs = cross_spectrum(X1, X2, p)
    R = cs.C / np.maximum(np.abs(cs.C), 1e-30)
    corr = np.real(np.fft.ifft2(R))
    ny, nx = corr.shape
    k = np.unravel_index(np.argmax(corr), corr.shape)

    def _sub(axis_vals):
        a, b, c = axis_vals
        den = a - 2 * b + c
        return 0.0 if den == 0 else 0.5 * (a - c) / den

    dy = _sub([corr[(k[0] - 1) % ny, k[1]], corr[k], corr[(k[0] + 1) % ny, k[1]]])
    dx = _sub([corr[k[0], (k[1] - 1) % nx], corr[k], corr[k[0], (k[1] + 1) % nx]])
    # a peak at index n > N/2 is a negative shift
    sy = k[0] + dy - (ny if k[0] > ny // 2 else 0)
    sx = k[1] + dx - (nx if k[1] > nx // 2 else 0)
    return np.array([sx * p, sy * p])


def suggest_band(diameters, p: float, n_pixels: int, peak_qd: float = 7.5) -> dict:
    r"""Fit band and region size matched to the *largest* species.

    Each species carries its velocity information mainly around its own
    structure-factor peak, at :math:`q_a \simeq Q_1/d_a`.  For a large size
    ratio the big grains' peak sits at low ``q``, so a band chosen for the small
    grains can exclude it altogether -- at ``R = 6`` the large peak falls at
    ``q d_s = 1.25``, right at the edge of a band starting at 1.0, and the fit
    then has almost no leverage on the large species.  Two things follow: the
    band must start below ``Q_1/d_l``, and the region of interest must be large
    enough that the wavevector grid ``2 pi / (roi p)`` actually resolves it.

    Returns ``{"q_min", "q_max", "roi"}``.
    """
    d = np.atleast_1d([float(x) for x in (diameters.values() if isinstance(diameters, dict) else diameters)])
    d_max, d_min = float(d.max()), float(d.min())
    if d_max == d_min:
        # single species: nothing to separate, so use the whole reliable band
        q_min = 0.5
    else:
        q_min = 0.5 * peak_qd / d_max
    q_max = min(11.0 / d_min, 0.6 * np.pi / p)
    # need several grid steps below the large-species peak: 2 pi / (roi p) < q_min / 2
    roi_needed = 4.0 * np.pi / (max(q_min, 1.0) * p)
    roi = int(2 ** np.ceil(np.log2(max(128.0, roi_needed))))
    return {"q_min": float(q_min), "q_max": float(q_max), "roi": int(min(roi, n_pixels))}


def species_weights(
    q: np.ndarray,
    diameters: dict[int, float],
    number_density: dict[int, float],
    H: float,
    S_ab: dict[tuple[int, int], np.ndarray] | None = None,
) -> dict[int, np.ndarray]:
    r"""Per-species weight in the cross-spectrum, *including* the cross partial.

    Write the frame-1 transform as a sum over species, :math:`\tilde X=A+B`.  A
    differential translation gives
    :math:`\tilde X_2 = Ae^{-\ii\theta_s}+Be^{-\ii\theta_l}`, so

    .. math::
        C = (|A|^2 + AB^*)e^{-\ii\theta_s} + (|B|^2 + BA^*)e^{-\ii\theta_l},

    and in expectation the weight attached to species ``a`` is *not* its own
    spectral density but

    .. math::
        W_a(q) = \sum_b \sqrt{\rho_a\rho_b}\,v_av_b\,F(qa_a)F(qa_b)\,S^{\rm AL}_{ab}(q),

    i.e. its own term plus **half-open share of the cross term**: every ``(a,b)``
    term of the spectral density, Eq.~(bipartial), attaches to species ``a``
    through the factor ``A`` it contains.  By construction
    :math:`\sum_a W_a = \tilde\chi`, the total spectral density.

    With ``S_ab`` omitted the partials default to :math:`\delta_{ab}`, which is
    the uncorrelated-species limit and is exact for a Poisson mixture.

    Including the cross partial is not a refinement.  ``S_sl`` is substantially
    non-zero in a dense mixture and is often negative, so ``W_a`` can be
    negative; a model built from positive weights alone forces the fitted phase
    to lie between the two species' phases, whereas the measured effective
    displacement demonstrably falls outside that interval at low ``q``.  Omitting
    it does not degrade the fit gracefully -- it makes it wrong.
    """
    types = sorted(diameters)
    F = {a: form_factor(q * diameters[a] / 2.0) for a in types}
    v = {a: sphere_volume(diameters[a]) for a in types}
    out = {}
    for a in types:
        w = np.zeros_like(np.asarray(q, dtype=float))
        for b in types:
            # Ashcroft-Langreth partials tend to delta_ab at large k, so the
            # no-information default is the Kronecker delta -- NOT unity for the
            # cross term, which would assert perfect inter-species correlation.
            S = np.ones_like(w) if a == b else np.zeros_like(w)
            if S_ab is not None and (a, b) in S_ab:
                S = S_ab[(a, b)]
            w = w + (np.sqrt(number_density[a] * number_density[b]) * v[a] * v[b] * F[a] * F[b] * S)
        out[a] = H * w
    return out


def _band(cs: CrossSpectrum, q_min: float, q_max: float):
    qm = cs.qmag()
    m = (qm >= q_min) & (qm <= q_max)
    qx = np.broadcast_to(cs.qx[None, :], qm.shape)[m]
    qy = np.broadcast_to(cs.qy[:, None], qm.shape)[m]
    return qx, qy, qm[m], cs.C[m]


def fit_displacement(
    cs: CrossSpectrum, q_min: float = 0.0, q_max: float | None = None, u0: np.ndarray | None = None
) -> np.ndarray:
    """Single-species displacement from the cross-spectrum phase ramp.

    Maximises ``Re sum_q C(q) exp(+i q.u)`` over ``u``: the maximum-likelihood
    estimator for a common phase ramp, weighting each bin by its own ``|C|`` so
    that high-power bins near the structure peak dominate.
    """
    from scipy.optimize import minimize

    q_max = 0.6 * cs.q_nyquist if q_max is None else q_max
    qx, qy, _, C = _band(cs, max(q_min, 1e-12), q_max)
    if u0 is None:
        u0 = np.zeros(2)

    def neg(u):
        return -float(np.real(C * np.exp(1j * (qx * u[0] + qy * u[1]))).sum())

    res = minimize(
        neg, np.asarray(u0, dtype=float), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000)
    )
    return res.x


@dataclass(frozen=True)
class SpeciesVelocity:
    """Result of a two-species displacement fit."""

    displacement: dict[int, np.ndarray]
    amplitude: dict[int, complex]
    residual: float
    success: bool

    def velocity(self, dt: float) -> dict[int, np.ndarray]:
        return {t: u / dt for t, u in self.displacement.items()}


def fit_species_displacements(
    cs: CrossSpectrum,
    diameters: dict[int, float],
    number_density: dict[int, float],
    H: float,
    S_ab: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] | None = None,
    q_min: float = 0.5,
    q_max: float | None = None,
    u0: dict[int, np.ndarray] | None = None,
    bound: float | None = None,
) -> "SpeciesVelocity":
    r"""Fit one displacement per species to the mixture cross-spectrum.

    Model: :math:`C(\bm q)=\sum_a A_a W_a(q)\,e^{-\ii\bm q\cdot\bm u_a}` with the
    weights of :func:`species_weights`.

    The amplitudes ``A_a`` enter linearly and the displacements non-linearly, so
    they are separated by variable projection: for each trial set of
    displacements the amplitudes follow in closed form from complex linear least
    squares, and only the displacements are searched over.  That turns a
    six-parameter fit into a four-parameter one and removes the strong
    amplitude--displacement coupling that otherwise stalls the optimiser.

    ``S_ab`` supplies the measured partial structure factors as
    ``{(a, b): (k, S)}``, interpolated onto the fit band.  They matter: see
    :func:`species_weights`.

    ``bound`` limits ``|u|`` per component; it defaults to the phase-wrapping
    limit ``pi / q_max``, beyond which the model has aliased solutions that the
    optimiser will happily fall into.
    """
    from scipy.optimize import least_squares

    q_max = 0.6 * cs.q_nyquist if q_max is None else q_max
    qx, qy, qm, C = _band(cs, max(q_min, 1e-12), q_max)
    types = sorted(diameters)

    S_on_band = None
    if S_ab is not None:
        S_on_band = {ab: np.interp(qm, kS[0], kS[1]) for ab, kS in S_ab.items()}
    Wd = species_weights(qm, diameters, number_density, H, S_on_band)
    W = np.stack([Wd[t] for t in types], axis=1)

    if u0 is None:
        u0 = {t: np.zeros(2) for t in types}
    x0 = np.concatenate([np.asarray(u0[t], dtype=float) for t in types])
    lim = float(np.pi / q_max) if bound is None else float(bound)
    x0 = np.clip(x0, -0.999 * lim, 0.999 * lim)

    def design(x):
        M = np.empty((len(qm), len(types)), dtype=complex)
        for i in range(len(types)):
            M[:, i] = W[:, i] * np.exp(-1j * (qx * x[2 * i] + qy * x[2 * i + 1]))
        return M

    def resid(x):
        M = design(x)
        A, *_ = np.linalg.lstsq(M, C, rcond=None)
        r = C - M @ A
        return np.concatenate([r.real, r.imag])

    out = least_squares(resid, x0, bounds=(-lim, lim), xtol=1e-13, ftol=1e-13, max_nfev=20000)
    M = design(out.x)
    A, *_ = np.linalg.lstsq(M, C, rcond=None)
    r = C - M @ A
    return SpeciesVelocity(
        displacement={t: out.x[2 * i : 2 * i + 2] for i, t in enumerate(types)},
        amplitude={t: complex(A[i]) for i, t in enumerate(types)},
        residual=float(np.linalg.norm(r) / max(np.linalg.norm(C), 1e-30)),
        success=bool(out.success),
    )


# --------------------------------------------------------------------------
# maximum-likelihood species fit
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class SpeciesVelocityML:
    """Result of :func:`fit_species_displacements_ml`.

    ``amplitude[a]`` multiplies the supplied number density of species ``a``;
    a value near one means the supplied density was right.  ``kappa`` is the
    fitted relative model-error variance (see the function docstring).
    """

    displacement: dict[int, np.ndarray]
    amplitude: dict[int, float]
    kappa: float
    neg_log_likelihood: float
    n_modes: int
    success: bool

    def velocity(self, dt: float) -> dict[int, np.ndarray]:
        return {t: u / dt for t, u in self.displacement.items()}


def _pair_statistics(X1, X2, p, q_min, q_max, window, alpha):
    """Per-mode |z1|^2, |z2|^2 and z2 z1* over one half-plane of the band."""
    from .psd import _window2d, pixel_mtf2

    X1 = np.asarray(X1, dtype=float)
    X2 = np.asarray(X2, dtype=float)
    if X1.shape != X2.shape:
        raise ValueError("frames must have the same shape")
    W = _window2d(X1.shape, window, alpha)
    sw = W.sum()
    scale = p / np.sqrt((W**2).sum())  # so that E|z|^2 is the PSD in length**4
    z1 = np.fft.fft2(W * (X1 - (W * X1).sum() / sw)) * scale
    z2 = np.fft.fft2(W * (X2 - (W * X2).sum() / sw)) * scale
    ny, nx = X1.shape
    qx = 2.0 * np.pi * np.fft.fftfreq(nx, d=p)
    qy = 2.0 * np.pi * np.fft.fftfreq(ny, d=p)
    QX = np.broadcast_to(qx[None, :], (ny, nx))
    QY = np.broadcast_to(qy[:, None], (ny, nx))
    Q = np.hypot(QX, QY)
    # z(-q) = conj z(q): keep one of each conjugate pair, or every mode counts twice
    half = (QY > 0) | ((QY == 0) & (QX > 0))
    m = half & (Q >= q_min) & (Q <= q_max)
    return dict(
        qx=QX[m],
        qy=QY[m],
        q=Q[m],
        M2=pixel_mtf2(qx, qy, p)[m],
        P1=np.abs(z1[m]) ** 2,
        P2=np.abs(z2[m]) ** 2,
        C=(z2 * np.conj(z1))[m],
    )


def fit_species_displacements_ml(
    X1: np.ndarray,
    X2: np.ndarray,
    p: float,
    diameters: dict[int, float],
    number_density: dict[int, float],
    H: float,
    P_noise: float = 0.0,
    S_ab: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] | None = None,
    q_min: float = 0.5,
    q_max: float | None = None,
    window: str = "tukey",
    alpha: float = 0.25,
    two_d: bool = True,
    free_amplitude: bool = True,
    kappa: float | None = None,
    u0: dict[int, np.ndarray] | None = None,
) -> SpeciesVelocityML:
    r"""Species displacements by Gaussian (Whittle) maximum likelihood on a frame pair.

    Why the cross-spectrum fit is not enough
    ----------------------------------------
    In one Fourier mode the frames are :math:`z_1=A+B` and
    :math:`z_2=Ae^{-\ii\theta_a}+Be^{-\ii\theta_b}`, with
    :math:`\theta_a=\bm q\cdot\bm u_a`.  The per-species amplitudes ``A, B`` are
    unknown, so *any* pair of displacements fits a single mode exactly.  The
    displacements are identified only through the statistics of ``A`` and ``B``
    across modes.  :func:`fit_species_displacements` fits the *expected*
    cross-spectrum to one realisation of it, whose per-mode powers and cross
    terms scatter by order unity; that scatter is a model error which does not
    fall with photon count.

    The model used here
    -------------------
    Treat :math:`(z_1,z_2)` in each mode as zero-mean complex Gaussian with
    covariance

    .. math::
        \Sigma_{11} = \sum_{ab} w_{ab} + P_n,\quad
        \Sigma_{22} = \sum_{ab} w_{ab}\cos(\theta_a-\theta_b) + P_n,\quad
        \Sigma_{21} = \sum_a e^{-\ii\theta_a}\sum_b w_{ab},

    where :math:`w_{ab}=\sqrt{\alpha_a\alpha_b}\,W_{ab}\,|M_{\rm pix}|^2`,
    :math:`W_{ab}=H\sqrt{\rho_a\rho_b}v_av_bF_aF_bS_{ab}`, and
    :math:`P_n` is the photon-noise floor, which enters the two auto-terms only.
    The likelihood uses all three statistics :math:`|z_1|^2`, :math:`|z_2|^2`
    and :math:`z_2z_1^*`, not the cross-spectrum alone.

    Free parameters: the displacements; one amplitude :math:`\alpha_a` per
    species (``free_amplitude``), so only the *shapes* of the form factors and
    partials are needed and no weights are taken from a reference packing; and
    a relative model-error variance :math:`\kappa`, added as
    :math:`\kappa\sum_{ab}w_{ab}` to both auto-terms.

    Why :math:`\kappa` is needed
    ----------------------------
    Without noise, :math:`\det\Sigma\to0` wherever only one species contributes
    (near the other species' form-factor zeros) and as
    :math:`\bm q\cdot(\bm u_a-\bm u_b)\to0`.  Those modes then receive unbounded
    weight and any modelling error there dominates; with :math:`\kappa=0` the
    noise-free fit does not leave its starting point.  Fitting :math:`\kappa` by
    maximum likelihood lets the data set the regularisation: on Poisson spheres,
    where the model is exact, it converges to ~1e-7; with approximate partials
    (Percus--Yevick for a DEM packing) it will be larger.  A fixed
    :math:`\kappa=10^{-2}` biases the displacements low by about 1%.

    Tested range
    ------------
    Bidisperse Poisson spheres, ``R = 2``, 512 px periodic frames, one species
    shifted by 0.05 ``d_s``, ``c = 0.25-0.75``, number densities supplied 30%
    low: displacement error 0.1% (sd) noise-free and 0.5% at
    :math:`N_0=10^3-10^4`, for both the moved and the fixed species, against
    17-21% for :func:`fit_species_displacements` on the same frames.  Not yet
    tested on structured (DEM) packings, on non-periodic frames, or with
    detector blur.

    ``S_ab`` takes ``{(a, b): (k, S)}`` as in :func:`fit_species_displacements`;
    omitted, the partials are :math:`\delta_{ab}`.  ``P_noise`` is the flat floor
    on the detector grid (e.g. :func:`.detector.noise_psd_field`), *not*
    divided by the pixel MTF.  ``two_d=False`` fits the row (axis-0) component
    only.  Displacements are ``(ux, uy)`` = (axis 1, axis 0), as elsewhere in
    this module.
    """
    from scipy.optimize import minimize

    q_max = 0.6 * np.pi / p if q_max is None else q_max
    s = _pair_statistics(X1, X2, p, max(q_min, 1e-12), q_max, window, alpha)
    types = sorted(diameters)
    na = len(types)
    q = s["q"]
    F = {a: form_factor(q * diameters[a] / 2.0) for a in types}
    v = {a: sphere_volume(diameters[a]) for a in types}
    W0 = {}
    for a in types:
        for b in types:
            S = np.ones_like(q) if a == b else np.zeros_like(q)
            if S_ab is not None and (a, b) in S_ab:
                kS = S_ab[(a, b)]
                S = np.interp(q, kS[0], kS[1])
            elif S_ab is not None and (b, a) in S_ab:
                kS = S_ab[(b, a)]
                S = np.interp(q, kS[0], kS[1])
            W0[(a, b)] = H * np.sqrt(number_density[a] * number_density[b]) * v[a] * v[b] * F[a] * F[b] * S * s["M2"]

    nu = 2 if two_d else 1
    n_amp = na if free_amplitude else 0
    fit_kappa = kappa is None
    lim = np.pi / q_max

    def unpack(x):
        u = {}
        for i, a in enumerate(types):
            u[a] = np.array(x[i * nu : (i + 1) * nu]) if two_d else np.array([0.0, x[i]])
        al = {a: (float(np.exp(x[na * nu + i])) if free_amplitude else 1.0) for i, a in enumerate(types)}
        kap = float(np.exp(x[-1])) if fit_kappa else float(kappa)
        return u, al, kap

    def nll(x):
        u, al, kap = unpack(x)
        if any(np.any(np.abs(u[a]) >= lim) for a in types):
            return 1e300
        th = {a: s["qx"] * u[a][0] + s["qy"] * u[a][1] for a in types}
        sig = 0.0
        s22 = 0.0
        s21 = 0j
        for a in types:
            for b in types:
                w = np.sqrt(al[a] * al[b]) * W0[(a, b)]
                sig = sig + w
                s22 = s22 + w * np.cos(th[a] - th[b])
                s21 = s21 + w * np.exp(-1j * th[a])
        s11 = sig * (1.0 + kap) + P_noise
        s22 = s22 + kap * sig + P_noise
        det = s11 * s22 - np.abs(s21) ** 2
        if np.any(det <= 0):
            return 1e300
        quad = (s22 * s["P1"] + s11 * s["P2"] - 2.0 * np.real(np.conj(s21) * s["C"])) / det
        return float(np.sum(np.log(det) + quad))

    if u0 is None:
        # common motion is the natural start; it is also the well-conditioned limit
        uc = phase_correlation_shift(X1, X2, p)
        u0 = {a: uc for a in types}
    x0 = np.zeros(na * nu + n_amp + (1 if fit_kappa else 0))
    for i, a in enumerate(types):
        ua = np.clip(np.asarray(u0[a], dtype=float), -0.9 * lim, 0.9 * lim)
        x0[i * nu : (i + 1) * nu] = ua if two_d else ua[1]
    if fit_kappa:
        x0[-1] = np.log(1e-3)  # start inside the region where det > 0
    res = minimize(
        nll, x0, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-6, maxiter=40000, maxfev=40000, adaptive=True)
    )
    u, al, kap = unpack(res.x)
    return SpeciesVelocityML(
        displacement=u,
        amplitude=al,
        kappa=kap,
        neg_log_likelihood=float(res.fun),
        n_modes=int(q.size),
        success=bool(res.success),
    )
