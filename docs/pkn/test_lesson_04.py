import unittest
import numpy as np
from lesson_04 import critical, estimate, moving, D, H, Ep, TIMES


class FrontTest(unittest.TestCase):
    def test_energy(self):
        pc, wc = critical(2)
        self.assertAlmostEqual(pc*wc/2, (2e6)**2/Ep)
        self.assertAlmostEqual(pc*np.sqrt(np.pi*H)/2, 2e6)

    def test_inverse(self):
        x = np.arange(12) + .5
        w = np.cbrt(3*.7*np.maximum(10.2-x, 0)/(4*D))
        np.testing.assert_allclose(estimate(w, 1.), [10.2, .7])

    def test_motion(self):
        for k in (0., 2., 6., 10.):
            a = moving(k)
            b = moving(k, n=160)
            c = moving(k, seed=.01)
            print(k, "L80 L160 Lseed", a[-1,0], b[-1,0], c[-1,0])
            self.assertLess(abs(a[-1,0]-b[-1,0]), .25)
            self.assertLess(abs(a[-1,0]-c[-1,0]), .01)
            self.assertLess(max(abs(a[:,3])), 1e-8)
            np.testing.assert_allclose(np.gradient(a[:,0])[20:-1], a[20:-1,1], rtol=.001)
            if not k:
                np.testing.assert_allclose(a[60:,1], .8*a[60:,0]/TIMES[60:], rtol=.001)
