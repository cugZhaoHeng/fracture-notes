import unittest
import numpy as np
from lesson_05 import simulate, cell_loss, loss_bins, H, KIC
from lesson_04 import moving


class CarterTest(unittest.TestCase):
    def test_cell(self):
        cl = 5e-5
        a = np.array([0., 6., 9., 11.])
        np.testing.assert_allclose(cell_loss(50, a, 8, 10, cl),
            .01*np.array([np.sqrt(10)-np.sqrt(8), 2-np.sqrt(2), 1, 0]))
        self.assertAlmostEqual(cell_loss(50, 0., 0, 25, cl), .05)

    def test_uniform_motion(self):
        times = np.array([0., 1., 4.])
        for n in (3, 20, 80):
            q = loss_bins(np.linspace(0, 8, n+1), 2*times, times, 5e-5)
            self.assertAlmostEqual(q.sum(), 4*H*5e-5*2*2/3*(4**1.5-1))

    def test_reference(self):
        baseline = moving(KIC)
        rows, _, _ = simulate(0.)
        self.assertLess(abs(rows[-1,1]-baseline[-1,0]), .02)

    def test_refine(self):
        cl = 5e-5
        base, x, t = simulate(cl)
        # 独立积分：令 u=sqrt(T-t)，在时间上积分前缘历史，已计双翼。
        u = np.linspace(0, np.sqrt(240.), 100001)
        check = 8*H*cl*np.trapezoid(np.interp(240-u**2, t, x), u)
        self.assertAlmostEqual(base[-1,5], check, places=6)
        print("independent leak", check)
        for n, dt in [(80,.25), (160,.5)]:
            a, _, _ = simulate(cl, n, dt)
            print(n, dt, a[-1,1:6], flush=True)
            np.testing.assert_allclose(a[-1,1:6], base[-1,1:6], rtol=.005)
            self.assertLess(max(abs(a[:,-1])), 1e-8)
