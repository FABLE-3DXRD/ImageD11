"""PBP checks its symmetry name in the main process.

The workers look the name up in the multiprocessing.Pool initializer. An
error raised there makes the Pool respawn the worker forever, so a bad name
(such as "trigonal", refused by sym_u.getgroup) would hang instead of failing.
"""
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

if int(sys.version_info.major) == 2:
    raise unittest.SkipTest('Skipping point_by_point tests on Python 2')
else:
    from ImageD11.sinograms import point_by_point


class FakeDataSet(object):
    """The attributes PBP.__init__ reads from a DataSet."""
    ybincens = np.linspace(-1.0, 1.0, 5)
    ystep = 0.5


class TestPBPSymmetry(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_init_accepts_group_name(self):
        p = point_by_point.PBP("unused.par", FakeDataSet(), symmetry="hexagonal")
        self.assertEqual(p.symmetry, "hexagonal")

    def test_init_refuses_trigonal(self):
        self.assertRaises(ValueError, point_by_point.PBP,
                          "unused.par", FakeDataSet(), symmetry="trigonal")

    def test_init_refuses_unknown_name(self):
        self.assertRaises(Exception, point_by_point.PBP,
                          "unused.par", FakeDataSet(), symmetry="cubik")

    def test_point_by_point_checks_before_writing(self):
        # symmetry changed after __init__: refused before the output file
        # is opened and before any worker starts
        p = point_by_point.PBP("unused.par", FakeDataSet(), symmetry="cubic")
        p.symmetry = "trigonal"
        out = os.path.join(self.tmp, "grains.txt")
        with open(out, "w") as f:
            f.write("previous results\n")
        self.assertRaises(ValueError, p.point_by_point, out)
        with open(out) as f:
            self.assertEqual(f.read(), "previous results\n")


if __name__ == "__main__":
    unittest.main()
