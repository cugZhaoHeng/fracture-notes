import tempfile
from pathlib import Path
import unittest
import numpy as np
import lesson_06 as m
import lesson_05 as prev


class PumpTest(unittest.TestCase):
    def simulate(self, rows):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"pump.csv"
            path.write_text("stage,duration_min,rate_m3_min,fluid,viscosity_mPa_s\n"+rows, encoding="utf8")
            return m.simulate(path, n=32, max_dt=.5)

    def test_single_fluid(self):
        rows = self.simulate("a,1,5,A,10")["frames"]
        ref = prev.simulate(1e-5, n=32, duration=60)[0]
        np.testing.assert_allclose([r["L"] for r in rows], ref[:,1], rtol=1e-6)

    def test_schedule(self):
        d = self.simulate("a,1,5,A,10\nb,1,6,B,20\nc,1,0,,")
        f = d["frames"]
        self.assertEqual(f[59]["stored"][1], 0)
        self.assertGreater(f[60]["c"][0][1], 0)
        self.assertLess(f[60]["c"][-1][1], 1e-6)
        np.testing.assert_allclose(f[-1]["injected"], [5,6])
        self.assertLess(d["error"], 1e-7)

    def test_reverse(self):
        c = m.transport(np.eye(2), np.ones(2), np.array([1.2,.8]),
                        np.array([0.,-.2,0.]), 1, np.zeros(2), np.zeros(2))
        np.testing.assert_allclose(c, [[5/6,1/6],[0,1]])

    def test_table(self):
        with self.assertRaises(ValueError):
            self.simulate("a,1,5,A,10\nb,2,8,A,20")
