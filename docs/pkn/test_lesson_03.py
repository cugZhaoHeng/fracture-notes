import unittest
import numpy as np
import lesson_03 as m


class ArrayTest(unittest.TestCase):
    def test_against_loop(self):
        w = np.linspace(.002, 0, m.N)
        old = w.copy()
        dt = m.choose_dt(w, 1)
        expected = w.copy()
        q = [m.Qin]
        for i in range(m.N-1):
            q.append(m.H*m.D*(w[i]**4-w[i+1]**4)/m.dx)
        q.append(0.)
        for i in range(m.N):
            expected[i] += dt*(q[i]-q[i+1])/(m.H*m.dx)
        net, fluid, flux = m.fields(w)
        self.assertEqual(flux.size, m.N+1)
        self.assertTrue(np.isnan(fluid[-1]))
        np.testing.assert_allclose(fluid[:-1], net[:-1]+m.stress)
        np.testing.assert_allclose(flux, q, atol=1e-14)
        np.testing.assert_allclose(m.step(w, dt), expected, atol=1e-16)
        np.testing.assert_array_equal(w, old)

    def test_timing(self):
        rows, trace, err = m.run(seconds=20)
        self.assertLessEqual(trace[:,2].max(), .35)
        self.assertLess(err, 1e-10)
        self.assertAlmostEqual(rows[0][2], .804573043)
        self.assertEqual(len(rows), 20)
        _, bad, _ = m.run(False, 20)
        self.assertLess(bad[-1,-1], 0)
        self.assertAlmostEqual(bad[-1,0]+bad[-1,1], 16.3)
