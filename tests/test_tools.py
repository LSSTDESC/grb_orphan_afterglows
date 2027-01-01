""" Unit test for the tools module
"""
import unittest
import numpy as np

from orphans.tools import flux_to_mag, ObsTime, obs_duration_th


class ToolsTestCase(unittest.TestCase):
    """ Test class for the ghosts.tools module"""
    def test_flux_to_mag(self):
        """ Verify we get the correct magnitude"""
        mag = flux_to_mag(3631000)
        self.assertAlmostEqual(mag, 0, delta=0.001)  # add assertion here

    def test_obs_duration_th(self):
        """ ObsTime and obs_duration_th agree and give durations in days """
        t = np.array([1e3, 1e4, 1e5, 1e6])
        mag = np.array([26.0, 23.0, 22.5, 25.0])
        expected = (1e5 - 1e4) / 86400.0  # seconds -> days
        self.assertAlmostEqual(ObsTime(t, mag), expected)
        self.assertAlmostEqual(obs_duration_th(t, mag), expected)
        self.assertEqual(ObsTime(t, mag), obs_duration_th(t, mag))

    def test_obs_duration_spans_first_to_last_visible(self):
        """ Duration spans from first to last point below the 24.5 limit """
        t = np.array([1.0, 2.0, 3.0, 4.0])
        mag = np.array([24.0, 23.0, 24.5, 24.0])  # points 1,2,4 visible
        expected = (4.0 - 1.0) / 86400.0
        self.assertAlmostEqual(ObsTime(t, mag), expected)

    def test_obs_duration_zero_when_never_observed(self):
        """ Duration is zero when no point is brighter than the limit """
        t = np.array([1.0, 2.0])
        mag = np.array([25.0, 26.0])
        self.assertEqual(ObsTime(t, mag), 0)
        self.assertEqual(obs_duration_th(t, mag), 0)


if __name__ == '__main__':
    unittest.main()
