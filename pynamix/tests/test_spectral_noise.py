"""Photon-noise floor handling and the maximum-likelihood species fit."""

import unittest

import numpy as np

from pynamix.spectral import detector, invert, psd, velocity
from pynamix.tests.spectral_fixtures import bidisperse_spheres, project


def _radial(P, ref):
    return psd.radial_average(psd.deconvolve_pixel_mtf(psd.Psd2D(ref.qx, ref.qy, P, ref.p)))


class TestNoiseFloor(unittest.TestCase):
    def test_cross_psd_of_independent_noise_has_no_floor(self):
        rng = np.random.default_rng(0)
        a, b = rng.normal(size=(2, 256, 256))
        auto = psd.welch_psd2d(a, 0.1, roi=128)
        cross = psd.welch_cross_psd2d(a, b, 0.1, roi=128)
        self.assertLess(abs(cross.P.mean()) / auto.P.mean(), 0.02)

    def test_cross_psd_of_identical_frames_is_the_psd(self):
        rng = np.random.default_rng(1)
        a = rng.normal(size=(256, 256))
        auto = psd.welch_psd2d(a, 0.1, roi=128)
        cross = psd.welch_cross_psd2d(a, a, 0.1, roi=128)
        self.assertLess(np.max(np.abs(cross.P - auto.P)) / auto.P.max(), 1e-12)

    def test_white_floor_must_be_removed_before_the_mtf_division(self):
        """Pixel-independent noise is not filtered by the pixel aperture."""
        rng = np.random.default_rng(2)
        sigma2, p = 1.0, 0.1
        x = rng.normal(scale=np.sqrt(sigma2), size=(256, 256))
        pg = psd.welch_psd2d(x, p, roi=256, window="boxcar")
        Pn = sigma2 * p**2
        before = _radial(psd.subtract_noise_floor(pg, Pn).P, pg)
        after = _radial(pg.P, pg)
        hi = before.q > 0.4 * np.pi / p
        # correct order leaves no floor; scalar subtraction afterwards leaves a rising residual
        self.assertLess(abs(before.P[hi].mean()) / Pn, 0.05)
        self.assertGreater((after.P[hi] - Pn).mean() / Pn, 0.1)

    def test_self_term_concentration_is_unbiased_by_noise_once_the_floor_is_removed(self):
        rng = np.random.default_rng(3)
        L, ds, dl, npx = 16.0, 1.0, 2.0, 512
        cen, rad = bidisperse_spheres(L=L, d_s=ds, d_l=dl, n_s=1170, n_l=146, seed=5)
        X, p = project(cen, rad, L, npx)
        mu = 2.0 / X.mean()

        def c_of(P, ref):
            return invert.concentration_from_self_term(invert.fit_self_term(_radial(P, ref), L, [ds, dl]), dl)

        ref = psd.welch_psd2d(X, p, roi=npx)
        c0 = c_of(ref.P, ref)
        Xh = detector.simulate(X, mu, 1e3, rng=rng)
        pg = psd.welch_psd2d(Xh, p, roi=npx)
        Pn = detector.noise_psd_field(Xh, mu, 1e3, p)
        raw = c_of(pg.P, pg)
        fixed = c_of(psd.subtract_noise_floor(pg, Pn).P, pg)
        a, b = detector.simulate(X, mu, 5e2, rng=rng), detector.simulate(X, mu, 5e2, rng=rng)
        split = c_of(psd.welch_cross_psd2d(a, b, p, roi=npx).P, pg)
        self.assertGreater(raw - c0, 0.05)
        self.assertLess(abs(fixed - c0), 0.04)
        self.assertLess(abs(split - c0), 0.04)


class TestSpeciesFitML(unittest.TestCase):
    def _pair(self, shift_large, n_pixels=256):
        L, d_s, d_l, n_s, n_l = 16.0, 1.0, 2.0, 1170, 146
        centres, radii = bidisperse_spheres(L=L, d_s=d_s, d_l=d_l, n_s=n_s, n_l=n_l, seed=4)
        X1, p = project(centres, radii, L, n_pixels)
        moved = centres.copy()
        moved[n_s:, 1] += shift_large  # large grains only, along axis 0
        X2, _ = project(np.mod(moved, L), radii, L, n_pixels)
        return X1, X2, p, {1: d_s, 2: d_l}, {1: n_s / L**3, 2: n_l / L**3}, L

    def test_differential_motion_noise_free(self):
        """The case the cross-spectrum fit gets wrong: one species moves, one does not."""
        X1, X2, p, d, rho, L = self._pair(0.05)
        rho_wrong = {a: 0.7 * r for a, r in rho.items()}
        out = velocity.fit_species_displacements_ml(
            X1, X2, p, d, rho_wrong, H=L, q_max=20.0, window="boxcar", two_d=False
        )
        self.assertLess(abs(out.displacement[2][1] - 0.05), 0.0025)
        self.assertLess(abs(out.displacement[1][1]), 0.0025)
        self.assertLess(abs(out.amplitude[2] * 0.7 - 1.0), 0.1)

    def test_differential_motion_with_photon_noise(self):
        X1, X2, p, d, rho, L = self._pair(0.05)
        rng = np.random.default_rng(9)
        mu = 2.0 / X1.mean()
        a, b = detector.simulate(X1, mu, 1e4, rng=rng), detector.simulate(X2, mu, 1e4, rng=rng)
        Pn = detector.noise_psd_field(a, mu, 1e4, p)
        out = velocity.fit_species_displacements_ml(a, b, p, d, rho, H=L, P_noise=Pn, q_max=20.0, window="boxcar")
        self.assertLess(np.hypot(*(out.displacement[2] - [0.0, 0.05])), 0.005)
        self.assertLess(np.hypot(*out.displacement[1]), 0.005)


if __name__ == "__main__":
    unittest.main()
