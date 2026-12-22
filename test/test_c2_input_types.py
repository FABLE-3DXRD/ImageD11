from __future__ import print_function

import unittest

import numpy as np

from ImageD11 import cImageD11, sparseframe
from ImageD11.columnfile import colfile_from_dict
from ImageD11.grain import grain
from ImageD11.parameters import parameters
from ImageD11.transform import Ctransform

# f2py converted the type and layout of its inputs. c2ImageD11 raises an
# exception instead, so ImageD11 has to convert them.

PARS = {
    "distance": 150000.0, "y_center": 1024.0, "z_center": 1024.0,
    "y_size": 50.0, "z_size": 50.0, "o11": 1, "o12": 0, "o21": 0, "o22": -1,
    "tilt_x": 0.01, "tilt_y": -0.02, "tilt_z": 0.015, "wavelength": 0.3,
    "wedge": 0.5, "chi": 0.3, "omegasign": 1.0, "t_x": 0, "t_y": 0, "t_z": 0,
}


class TestColumnTypes(unittest.TestCase):
    def setUp(self):
        rng = np.random.RandomState(0)
        # integers, so that every type holds the same values
        self.sc, self.fc, self.om = rng.randint(0, 2048, (3, 100)).astype(float)

    def gv(self, sc, fc, om, method):
        cf = colfile_from_dict({"sc": sc, "fc": fc, "omega": om})
        cf.parameters = parameters(**PARS)
        getattr(cf, method)()
        return np.array((cf.gx, cf.gy, cf.gz))

    def test_updates(self):
        for method in ("updateGeometry", "updateGV"):
            ref = self.gv(self.sc, self.fc, self.om, method)
            for t in (np.float32, np.int32, np.int64, np.uint16):
                got = self.gv(self.sc.astype(t), self.fc.astype(t),
                              self.om.astype(t), method)
                self.assertTrue((got == ref).all(), (method, t))

    def test_strided_and_local(self):
        c = Ctransform(PARS)
        a = np.array((self.sc, self.fc, self.om)).T
        xpos = np.arange(100)
        ref = c.sf2gvlocal(self.sc, self.fc, self.om, xpos.astype(float))
        got = c.sf2gvlocal(a[:, 0], a[:, 1], a[:, 2], xpos)
        self.assertTrue((got == ref).all())
        ref = c.sf2gv(self.sc, self.fc, self.om)
        self.assertTrue((c.sf2gv(a[:, 0], a[:, 1], a[:, 2]) == ref).all())


class TestGrainOrder(unittest.TestCase):
    def test_fortran_ubi(self):
        ubi = np.array([[4.0, 0.1, 0.0], [0.0, 4.0, 0.2], [0.1, 0.0, 4.0]])
        gv = np.random.RandomState(1).random_sample((50, 3))
        g = grain(np.asfortranarray(ubi))
        self.assertTrue((g.ubi == ubi).all())
        self.assertEqual(cImageD11.score(g.ubi, gv, 0.3), cImageD11.score(ubi, gv, 0.3))


class TestSparseMask(unittest.TestCase):
    def test_mask_types(self):
        data = np.random.RandomState(2).random_sample((20, 30)).astype(np.float32)
        i, j = np.nonzero(data > 0.7)
        for t in (bool, np.int8, np.uint8, np.int32):
            spf = sparseframe.from_data_mask((data > 0.7).astype(t), data, {})
            self.assertTrue((spf.row == i).all() and (spf.col == j).all(), t)


class TestSparseSmooth(unittest.TestCase):
    def setUp(self):
        rng = np.random.RandomState(3)
        self.frames = [
            sparseframe.from_data_cut(rng.randint(0, 100, (20, 30)).astype(np.uint16), 50)
            for _ in range(2)
        ]

    def test_frame(self):
        f = self.frames[0]
        ref = sparseframe.sparse_frame(f.row, f.col, f.shape)
        ref.set_pixels("intensity", f.pixels["intensity"].astype(np.float32))
        want = sparseframe.sparse_smooth(ref)
        self.assertTrue(want.max() > 0)
        for t in (np.uint16, np.uint32, np.int32, np.float64):
            f.set_pixels("intensity", ref.pixels["intensity"].astype(t))
            self.assertTrue((sparseframe.sparse_smooth(f) == want).all(), t)

    def scan(self, dtype):
        # SparseScan without a file
        s = object.__new__(sparseframe.SparseScan)
        s.nnz = np.array([f.nnz for f in self.frames])
        s.ipt = np.concatenate(([0], np.cumsum(s.nnz)))
        s.row = np.concatenate([f.row for f in self.frames])
        s.col = np.concatenate([f.col for f in self.frames])
        s.intensity = np.concatenate(
            [f.pixels["intensity"] for f in self.frames]).astype(dtype)
        s.names = ["intensity"]
        s.lmlabel()
        return s

    def test_scan_lmlabel(self):
        ref = self.scan(np.float32)
        self.assertTrue(ref.total_labels > 0)
        for t in (np.uint16, np.uint32):
            got = self.scan(t)
            self.assertTrue((got.labels == ref.labels).all(), t)
            self.assertTrue((got.signal == ref.signal).all(), t)


if __name__ == "__main__":
    unittest.main()
