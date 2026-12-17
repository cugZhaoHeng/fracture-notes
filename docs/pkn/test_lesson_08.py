import unittest
import numpy as np
import lesson_08 as m


class ClosureTest(unittest.TestCase):
    def test_open_bare_and_touch(self):
        b0 = 4/1.59
        pc = m.SIGMA + m.K*b0
        r = m.close(np.array([pc+1,pc,pc-1]),4.,0.)
        self.assertEqual(r["s"][0], 0)
        self.assertAlmostEqual(r["w"][1], b0)
        self.assertGreater(r["s"][2],0)
        empty = m.close(25.,0.,0.)
        self.assertEqual(float(empty["w"]),0.)
        self.assertEqual(float(empty["fc"]),0.)

    def test_path(self):
        a = m.arrays(np.array([4.]*3), np.array([0.,1.,.5]),np.array([43.73274]*3))
        np.testing.assert_allclose(a["p"]+a["s"],m.SIGMA+m.K*a["w"], atol=1e-8)
        contact = a["contact"]
        solid = (a["w"]+a["embed"])*.001*(1-a["phi"])*2650
        np.testing.assert_allclose(solid[contact],4.)
        for key in ["w","fc","perm"]:
            self.assertTrue(np.all(np.diff(a[key][contact].reshape(-1,3),axis=0)<=1e-10))
        self.assertGreater(a["fc"][-1,1],a["fc"][-1,0])

    def test_units(self):
        self.assertAlmostEqual(1000*0.3048/304.8,1.)
        a=m.properties(0,4.,0.)
        b=m.properties(0,4.,1.)
        self.assertAlmostEqual(float(b[-1]/a[-1]),9.)
        self.assertAlmostEqual(float(a[2]),0.)
        self.assertAlmostEqual(float(m.properties(8,4.,0.)[2]),0.)
