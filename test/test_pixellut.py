import unittest

import numpy as np

from ImageD11 import transform


class TestPixelLUTNoSpatial(unittest.TestCase):
    """PixelLUT without a spatial file: the pixel coordinates must be floats.

    compute_xyz_lab keeps the dtype of the pixel coordinates it is given, so an
    integer grid gives positions truncated to whole units of distance.
    """

    def test_matches_float_coordinates(self):
        pars = {
            "y_center": 1010.55,
            "z_center": 1114.2,
            "y_size": 75.0,
            "z_size": 75.0,
            "distance": 262511.0,
            "tilt_x": 0.0006,
            "tilt_y": 0.0011,
            "tilt_z": -0.0035,
            "o11": -1,
            "o12": 0,
            "o21": 0,
            "o22": -1,
            "wavelength": 0.17547,
            "shape": (64, 48),
        }
        lut = transform.PixelLUT(pars)
        slow, fast = np.mgrid[0:64, 0:48]
        tth, eta = transform.compute_tth_eta(
            (slow.ravel().astype(float), fast.ravel().astype(float)), **pars
        )
        self.assertTrue(np.allclose(lut.tth.ravel(), tth, atol=1e-10, rtol=0))
        self.assertTrue(np.allclose(lut.eta.ravel(), eta, atol=1e-10, rtol=0))


if __name__ == "__main__":
    unittest.main()
