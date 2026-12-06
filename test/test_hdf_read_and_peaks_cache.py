import os
import shutil
import tempfile
import unittest

import numpy as np

from ImageD11 import columnfile
from ImageD11.sinograms import dataset


class TestHdfReadAndPeaksCache(unittest.TestCase):
    def test_colfile_from_hdf_contiguous_writeable(self):
        rng = np.random.RandomState(3)
        n = 30
        cf = columnfile.colfile_from_dict(
            {
                "sc": rng.uniform(0, 100, n),
                "fc": rng.uniform(0, 100, n),
                "omega": rng.uniform(-180, 180, n),
                "Number_of_pixels": rng.randint(1, 50, n),
            }
        )
        tmpdir = tempfile.mkdtemp()
        try:
            h5path = os.path.join(tmpdir, "cols.h5")
            columnfile.colfile_to_hdf(cf, h5path)
            loaded = columnfile.colfile_from_hdf(h5path)
            for name in ("sc", "fc", "omega", "Number_of_pixels"):
                arr = getattr(loaded, name)
                self.assertEqual(arr.ndim, 1)
                self.assertTrue(arr.flags.c_contiguous)
                self.assertTrue(arr.flags.writeable)
                self.assertTrue(np.array_equal(arr, getattr(cf, name)))
        finally:
            shutil.rmtree(tmpdir)

    def test_release_peaks_cache(self):
        tmpdir = tempfile.mkdtemp()
        try:
            ds = dataset.DataSet(dataroot=tmpdir, analysisroot=tmpdir)
            ds._peaks_table = object()
            ds._pk2d = {"s_raw": np.zeros(2)}
            ds._pk4d = {"s_raw": np.zeros(1)}
            ds.release_peaks_cache()
            self.assertIsNone(ds._peaks_table)
            self.assertIsNone(ds._pk2d)
            self.assertIsNone(ds._pk4d)
        finally:
            shutil.rmtree(tmpdir)


if __name__ == "__main__":
    unittest.main()
