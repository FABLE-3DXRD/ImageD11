import unittest
import numpy as np

from ImageD11 import cImageD11, columnfile, parameters


def _make_sample_pars():
    return parameters.parameters(
        chi=0.0,
        distance=5881.148,
        o11=1,
        o12=0,
        o21=0,
        o22=1,
        omegasign=1.0,
        t_x=10.0,
        t_y=-5.0,
        t_z=2.0,
        tilt_x=-0.003,
        tilt_y=-0.002,
        tilt_z=0.017,
        wavelength=0.25,
        wedge=0.07,
        y_center=1000.0,
        y_size=1.5,
        z_center=980.0,
        z_size=1.5,
    )


def _make_sample_cf(n=50):
    rng = np.random.RandomState(42)
    cf = columnfile.colfile_from_dict(
        {
            "sc": rng.uniform(0, 2000, n),
            "fc": rng.uniform(0, 2000, n),
            "omega": rng.uniform(-180, 180, n),
            "sum_intensity": rng.uniform(10, 1000, n),
            "Number_of_pixels": rng.randint(1, 20, n, dtype=np.int64),
        }
    )
    cf.setparameters(_make_sample_pars())
    return cf


class TestPlanesTransition(unittest.TestCase):
    def test_contiguous_1d_and_inplace_reuse(self):
        cf = _make_sample_cf(64)
        cf.updateGeometry()
        geom_cols = ("xl", "yl", "zl", "tth", "eta", "ds", "gx", "gy", "gz")
        first_refs = {}
        for name in geom_cols:
            col = getattr(cf, name)
            self.assertEqual(col.ndim, 1)
            self.assertEqual(col.dtype, np.float64)
            self.assertTrue(col.flags.c_contiguous)
            self.assertIsNone(col.base, msg="%s unexpectedly shares a base buffer" % name)
            first_refs[name] = col

        # Calling updateGeometry again reuses buffers in-place
        cf.updateGeometry()
        for name in geom_cols:
            self.assertIs(getattr(cf, name), first_refs[name])

        # updateGV reuses gx/gy/gz in-place too
        cf.updateGV()
        for name in ("gx", "gy", "gz"):
            self.assertIs(getattr(cf, name), first_refs[name])

    def test_columnfile_vector_layouts(self):
        rng = np.random.RandomState(7)
        for n in (3, 17):
            gx = rng.normal(size=n)
            gy = rng.normal(size=n)
            gz = rng.normal(size=n)
            gv_aos = np.ascontiguousarray(np.column_stack((gx, gy, gz)))
            gv_soa = np.ascontiguousarray(np.vstack((gx, gy, gz)))
            gv_f = np.asfortranarray(gv_aos)
            gv_tup = (gx, gy, gz)

            ubi = np.eye(3, dtype=np.float64)
            tol = 0.2
            ref_score = cImageD11.score(ubi, gv_aos, tol)
            soa_layouts = [gv_f, gv_tup] + ([gv_soa] if n != 3 else [])
            for layout in soa_layouts:
                self.assertEqual(cImageD11.score(ubi, layout, tol), ref_score)

            ubi_ref = ubi.copy()
            rn, rsum = cImageD11.score_and_refine(ubi_ref, gv_aos, tol)
            for layout in soa_layouts:
                u = ubi.copy()
                ln, lsum = cImageD11.score_and_refine(u, layout, tol)
                self.assertEqual(ln, rn)
                self.assertAlmostEqual(lsum, rsum, places=10)
                self.assertTrue(np.allclose(u, ubi_ref))

            ref_lbl = np.full(n, -1, dtype=np.int32)
            ref_d2 = np.ones(n, dtype=np.float64)
            rn2 = cImageD11.score_and_assign(ubi, gv_aos, tol, ref_d2, ref_lbl, 0)
            for layout in soa_layouts:
                lbl = np.full(n, -1, dtype=np.int32)
                d2 = np.ones(n, dtype=np.float64)
                self.assertEqual(
                    cImageD11.score_and_assign(ubi, layout, tol, d2, lbl, 0), rn2
                )
                self.assertTrue(np.array_equal(lbl, ref_lbl))
                self.assertTrue(np.allclose(d2, ref_d2))

            ref_mat = ubi.copy()
            rnpk, rd2 = cImageD11.refine_assigned(ref_mat, gv_aos, ref_lbl, 0)
            for layout in soa_layouts:
                m = ubi.copy()
                npk, d2 = cImageD11.refine_assigned(m, layout, ref_lbl, 0)
                self.assertEqual(npk, rnpk)
                self.assertAlmostEqual(d2, rd2, places=10)
                self.assertTrue(np.allclose(m, ref_mat))

            rgba_ref = np.zeros((32, 32, 4), dtype=np.uint8)
            rot = np.eye(3, dtype=np.float64).ravel()
            cImageD11.splat(rgba_ref, gv_aos, rot, 32)
            for layout in soa_layouts:
                rgba = np.zeros((32, 32, 4), dtype=np.uint8)
                cImageD11.splat(rgba, layout, rot, 32)
                self.assertTrue(np.array_equal(rgba, rgba_ref))


if __name__ == "__main__":
    unittest.main()
