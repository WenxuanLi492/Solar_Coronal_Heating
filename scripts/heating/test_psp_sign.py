"""Analytical checks for the PSP feasibility audit. Run on SCC with python -B."""
import unittest

import numpy as np

import psp_sign_support as particles
import psp_sign_waves as waves
import psp_sign_joint as joint
import psp_sign_sensitivity as sensitivity


class TestSignPilot(unittest.TestCase):
    def test_band(self):
        np.testing.assert_allclose(particles.band(2.5, 1., .10), (8/15, 4/7))
        self.assertTrue(np.isnan(particles.band(1., 1.)[0]))
        self.assertTrue(np.isnan(particles.band(2., 1., .10)[0]))
        r = np.geomspace(1.01, 20., 100)
        lo, hi = particles.band(r, 1.)
        np.testing.assert_allclose(hi-lo, 1/(np.sqrt(r)*(1+np.sqrt(r))))
        np.testing.assert_allclose(waves.q_at(lo), 1/np.sqrt(r))

    def test_cold_doppler(self):
        m = np.array([.2, .98, 1., 1.05, 1.8, 4., 10.])
        q = np.linspace(.05, .98, len(m))
        j = q**3/(1-q*q)
        x = 1/q-q
        np.testing.assert_allclose(waves.cold_frequency(j, m), (m+q)*x)
        self.assertTrue(np.all(np.diff(waves.cold_frequency(j, 1.3)) < 0))

    def test_counterpropagating_cap(self):
        # Compare the analytic cap with a direct search over both independent roots.
        x = np.linspace(0., 20., 200001)
        ic = .5*x*(np.sqrt(x*x+4)-x)
        fm = .5*x*(np.sqrt(x*x+4)+x)
        m = np.array([.01, .5, .99, 1., 1.01, 1.7, 4., 10.])
        extrema = [max(np.max(ic-a*x), np.max(a*x-fm)) for a in m]
        np.testing.assert_allclose(waves.ambiguity(m), extrema, atol=1e-8, rtol=0.)

    def test_instrument(self):
        one = np.ones(1)
        speed = particles.SPEED
        for phi, theta, axis in ((0, 0, 0), (90, 0, 1), (35, 90, 2)):
            v = np.array(particles.motion(one, phi*one, theta*one)).ravel()
            np.testing.assert_allclose(v, np.eye(3)[axis]*speed, atol=1e-11)
        z = np.arange(35., dtype=float)
        idx = particles.fixed_blocks(z, np.array([3.5, 28.125]))
        np.testing.assert_array_equal(idx, np.repeat([0, 1, -1], [16, 16, 3]))
        with self.assertRaises(ValueError):
            particles.fixed_blocks(z, np.array([0., 9.]))

    def test_handedness_and_gaps(self):
        t = (np.arange(60*100)+.5)/100
        phase = t*2*np.pi*3
        for sign in (-1, 1):
            b = np.column_stack([np.cos(phase), -sign*np.sin(phase), 40*np.ones_like(t)])
            for frame in (1, -1):
                vector = b * [1, frame, frame]
                spec = waves.minute_spectrum(t, vector, 0)
                freq, sigma, good = spec[-1]
                k = np.argmin(abs(freq-3))
                self.assertTrue(good[k])
                self.assertAlmostEqual(sigma[k], sign, places=6)
        self.assertIsNone(waves.minute_spectrum(t[10:], b[10:], 0))
        self.assertIsNone(waves.minute_spectrum(np.delete(t, 400), np.delete(b, 400, axis=0), 0))
        self.assertIsNone(waves.minute_spectrum(t[::2], b[::2], 0))

    def test_common_frequency(self):
        # Rows differ by a missing ring, disjoint frequencies or a masked bin.
        rows = np.repeat(np.arange(5), 3)
        rings = np.tile([0, 1, 2], 5)
        rings[5] = 1
        hz = np.array([2., 2., 2., 2., 2., 2., 1., 2., 3.,
                       1.8, 2., 2.2, 1.8, 2., 2.2])
        allowed = np.ones((5, 89), bool)
        allowed[4, 9] = False
        found = joint.matched_bins(rows, rings, hz, allowed)
        np.testing.assert_array_equal(found.sum(1), [3, 0, 0, 1, 0])
        exact = joint.matched_bins(rows, rings, hz, allowed, radius=0)
        np.testing.assert_array_equal(exact.sum(1), [1, 0, 0, 0, 0])

    def test_wheel_guard(self):
        t = np.arange(-7., 190., 7)
        valid = np.ones(len(t), bool)
        speeds = np.tile([-5., 30., 40., 50.], (len(t), 1))
        speeds[t == 84, 0] = -6.
        valid[t == 161] = False
        dist = sensitivity.wheel_distance(
            np.arange(4)*60, np.array([5., 10., 15., 17.]), t, valid, speeds)
        np.testing.assert_array_equal(dist[0].min(1), [0., 0., 0., 2.])
        self.assertTrue(np.all(np.isneginf(dist[1:])))


if __name__ == "__main__":
    unittest.main()
