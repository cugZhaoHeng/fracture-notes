import unittest
import numpy as np
from pkn import Model, CASES, simulate


class TestPKN(unittest.TestCase):
    def test_constant(self):
        for dx in (5., 2.5):
            f = simulate(CASES["恒排量"], Model(dx=dx))["frames"]
            self.assertIsNone(f[0]["pressure"])
            self.assertAlmostEqual(f[-1]["volume"], 20.)
            self.assertAlmostEqual(f[-1]["L"]/f[120]["L"], 2**.8, delta=.07)
            self.assertAlmostEqual(f[-1]["width"]/f[120]["width"], 2**.2, delta=.02)
            self.assertAlmostEqual(f[-1]["net"], .8*f[-1]["width"])
            self.assertTrue(np.all(np.diff(f[-1]["profile"])<=0))

    def test_shut_in(self):
        f = simulate(CASES["中途停泵"])["frames"]
        self.assertAlmostEqual(f[-1]["volume"], 12.5)
        self.assertLess(f[-1]["net"], f[150]["net"])
        self.assertGreater(f[-1]["L"], f[150]["L"])

    def test_schedule(self):
        f = simulate([(5,0),(15,6),(20,3)])["frames"]
        self.assertEqual(f[5]["L"], 0)
        self.assertAlmostEqual(f[-1]["volume"], 1.25)
        with self.assertRaises(ValueError):
            simulate([(2,-1)])
        with self.assertRaises(ValueError):
            simulate([(60,5)], Model(cells=6))
