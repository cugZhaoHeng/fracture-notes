import unittest
import csv
import numpy as np
from lesson_07 import TABLE, simulate, hydraulics, run, DIA, terminal, RHO, G, WATER, AREA, Z


class TestSand(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = simulate(TABLE)
        with TABLE.open(encoding="utf-8-sig") as f:
            cls.sand = [float(r["sand_kg_m3_slurry"]) for r in csv.DictReader(f)]

    def test_velocity(self):
        for mu in (.003, .03, .05):
            v = terminal(DIA, mu)
            re = WATER*v*DIA/mu
            np.testing.assert_allclose(v*(1+.15*re**.687), (RHO-WATER)*G*DIA**2/(18*mu),rtol=1e-6)
            self.assertGreater(v[1],v[0])
            print("mu, V_mm_s, Re",mu,v*1000,re)
        self.assertAlmostEqual(np.interp(.5,AREA,Z),0.)

    def test_balance_and_refinement(self):
        for dx, dt in ((5,.5),(5,.25),(2.5,.25)):
            field = list(hydraulics(self.data,dx))
            case, rows = run(self.data,field,self.sand,dx=dx,dt_max=dt)
            self.assertIsNone(case["plug"])
            self.assertLess(case["error"], 1e-6)
            np.testing.assert_allclose(rows[-1][2:4],[8000,8000])
            self.assertGreater(rows[-1][7],rows[-1][6])
            print(dx,dt,"bed fine/coarse, peak, x90", rows[-1][6:8],rows[-1][-2:])
            narrow, rows = run(self.data,field,self.sand,throat=True,dx=dx,dt_max=dt)
            self.assertLess(narrow["bridge"],narrow["plug"])
            self.assertEqual(rows[-1][8],0.)
            self.assertGreater(rows[-1][9],0.)
            print("bridge, jam",narrow["bridge"],narrow["plug"])
