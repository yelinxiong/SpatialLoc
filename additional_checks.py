"""Synthetic release checks for SpatialLoc. Run beside spatialloc.py."""
import unittest

import numpy as np

import spatialloc


class SpatialLocReleaseChecks(unittest.TestCase):
    def measure(self, image):
        labels = np.full((3, 3), 7, dtype=int)
        return spatialloc.quantify(labels, np.zeros_like(labels), image, 2).iloc[0]

    def test_control_single_interior_pixel(self):
        image = np.full((3, 3), 2.0)
        image[1, 1] = 1.0
        row = self.measure(image)
        self.assertEqual((row.edge_px, row.interior_px, row.ratio), (8, 1, 2.0))
        self.assertAlmostEqual(row.fraction, 2 / 3)

    def test_masked_intensity_cannot_enter_quantification(self):
        image = np.ma.array(np.ones((3, 3)), mask=False)
        image.data[0, 0] = 81
        image.mask[0, 0] = True
        try:
            row = self.measure(image)
        except ValueError:
            return
        self.assertTrue(np.isnan(row.edge_mean) and np.isnan(row.ratio),
                        f"Hidden pixel reached output: edge mean {row.edge_mean}, ratio {row.ratio}")

    def test_negative_interior_requires_explicit_handling(self):
        image = np.full((3, 3), 2.0)
        image[1, 1] = -1.0
        try:
            row = self.measure(image)
        except ValueError:
            return
        self.assertTrue(np.isnan(row.fraction) and bool(row.reason),
                        f"fraction={row.fraction}, ratio={row.ratio}, reason={row.reason!r}")

    def test_cancellation_does_not_mean_both_zero(self):
        image = np.ones((3, 3))
        image[1, 1] = -1.0
        try:
            row = self.measure(image)
        except ValueError:
            return
        self.assertNotEqual(row.reason, "both_zero")


if __name__ == "__main__":
    unittest.main()
