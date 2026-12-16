import unittest
from itertools import product
from digit_lift import lift


class TestDigitLift(unittest.TestCase):
    def test_scalar(self):
        for p in (2, 3, 7, 11):
            for a, b, c in product(range(p), repeat=3):
                if not a:
                    continue
                for x in range(p):
                    if (a*x*x+b*x+c) % p or (2*a*x+b) % p == 0:
                        continue
                    fun = lambda t: (a*t[0]**2+b*t[0]+c,)
                    root, = lift(fun, (x,), p, 3)
                    brute = [j for j in range(x, p**3, p) if fun((j,))[0] % (p**3) == 0]
                    self.assertEqual(brute, [root])

    def test_rectangular(self):
        # Unconstrained coordinate 0, and a first pivot requiring a row swap.
        fun = lambda v: (v[2]**2-2, v[1]+2*v[2]-19)
        r = lift(fun, (-10, 6, 3), 7, 60)
        self.assertEqual(r[0], 4)
        self.assertEqual(tuple(t % 7 for t in r), (4, 6, 3))
        self.assertTrue(all(t % 7**60 == 0 for t in fun(r)))

    def test_large_signed(self):
        big = -(10**200+101)
        x, = lift(lambda t: (3*(t[0]-big),), (big,), 2, 701)
        self.assertEqual(x, big % 2**701)

    def test_singular_and_invalid(self):
        self.assertEqual(lift(lambda x: (x[0]**2,), (7,), 7, 1), (0,))
        for p, d, seed in [(9, 2, (0,)), (3, -1, (0,)), (2, 2, (1,)),
                           (7, 2, (0,)), (2, True, (0,)), (3, 1, (False,))]:
            with self.assertRaises(ValueError):
                lift(lambda x: (x[0]**2,), seed, p, d)

    def test_checker(self):
        for sys in (lambda x: (), lambda x: (0.0,), lambda x: (0,) if x[0] == 0
                    else (1, 1), lambda x: (x[0] // 3,)):
            with self.assertRaises(ValueError):
                lift(sys, (0,), 3, 2)


if __name__ == "__main__":
    unittest.main()
