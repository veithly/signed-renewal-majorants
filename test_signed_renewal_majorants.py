import random
import unittest

from signed_renewal_majorants import budget_holds, prefix_obstruction, renewal_prefix


class ExactRenewalTests(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(renewal_prefix([4, -1, 2], 4), (1, 4, 15, 58, 225))
        self.assertEqual(renewal_prefix([], 5), (1, 0, 0, 0, 0, 0))
        self.assertEqual(renewal_prefix(iter([1, 1]), 7), (1, 1, 2, 3, 5, 8, 13, 21))

    def test_independent_cauchy_product(self):
        rnd = random.Random(787921)
        for _ in range(900):
            c = [rnd.randint(-9, 9) for _ in range(rnd.randint(0, 17))]
            d = rnd.randrange(1, 50)
            a = renewal_prefix(c, d)
            product = [0] * (d + 1)
            for i, ci in enumerate([1] + [-v for v in c]):
                for j, aj in enumerate(a):
                    if i+j <= d:
                        product[i+j] += ci*aj
            self.assertEqual(product, [1] + [0] * d)

    def test_generated_certificates(self):
        rnd = random.Random(798028)
        for _ in range(900):
            r = rnd.randrange(0, 10)
            b = r + rnd.randrange(1, 8)
            c = rnd.randrange(0, 140)
            lead = b + (c + b-r-1)//(b-r) + rnd.randrange(0, 6)
            tail = [-c*r**j + rnd.randrange(0, 11) for j in range(rnd.randrange(0, 18))]
            self.assertTrue(budget_holds(lead, b, r, c))
            self.assertIsNone(prefix_obstruction([lead]+tail, b, r, c))
            coeff = renewal_prefix([lead]+tail, 55)
            self.assertTrue(all(y >= b*x > 0 for x,y in zip(coeff, coeff[1:])))

    def test_first_obstruction(self):
        self.assertEqual(prefix_obstruction([5, 10], 3, 2, 6), (1, 5, 9))
        self.assertEqual(prefix_obstruction([9, -6, -13, 500], 3, 2, 6), (3, -13, -12))
        self.assertIsNone(prefix_obstruction([7, 0, 0], 7, 0, 0))
        self.assertFalse(budget_holds(1, 3, 2, 0))

    def test_invalid_and_big_integers(self):
        x = 1 << 500
        self.assertEqual(renewal_prefix([x], 8)[-1], x**8)
        with self.assertRaises(ValueError):
            prefix_obstruction([], 2, 1, 0)
        with self.assertRaises(ValueError):
            budget_holds(5, 2, 2, 4)
        with self.assertRaises(TypeError):
            renewal_prefix([True], 2)
        with self.assertRaises(ValueError):
            renewal_prefix([1], -1)


if __name__ == "__main__":
    unittest.main()
