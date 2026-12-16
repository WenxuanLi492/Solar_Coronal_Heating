"""Exact algebra checks, using ascending powers and rational arithmetic."""
from fractions import Fraction as Q
from itertools import product, zip_longest
from math import comb
import unittest


def add(*terms):
    return list(map(sum, zip_longest(*terms, fillvalue=0)))


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def derivative(a, order=1):
    for _ in range(order):
        a = [i*x for i, x in enumerate(a)][1:]
    return a


def integral(a):
    return sum(Q(v, i+1) for i, v in enumerate(a))


def bump(l, m):
    return [0]*l + [(-1)**j*comb(m, j) for j in range(m+1)]


def local_change(l, m, n, o, d):
    weight = bump(l, m)
    weight = [x/integral(weight) for x in weight]
    g = bump(n, o)
    phi = [-1]+[Q(v, i+1) for i, v in enumerate(weight)]
    flux = add(derivative(g, 2), mul([-d, -1], derivative(g, 3)))
    residual = mul([d, 1], derivative(g, 4))
    assert not any(add(derivative(flux), residual))
    assert all(integral([0]*k+derivative(g, 4)) == 0 for k in range(4))
    assert all(integral([0]*k+residual) == 0 for k in range(3))
    direct = integral(mul(weight, flux))
    adjoint = add(mul([d, 1], derivative(weight, 3)), mul([4], derivative(weight, 2)))
    assert direct == integral(mul(phi, residual)) == integral(mul(adjoint, g))
    return direct


def tube_integral(n, k, delta, expansion, alpha, rate):
    """Unit tube. S=e^n on the cut range, e=x^2/2, e_cut=E-delta*r.

    At t=0 let A P0 = F(x) + lambda*r^k*S'(e) on x>0, F=1 near the cuts.
    Continue S smoothly to zero inside the plateau of F. On x<=0 the added
    term is zero. Choose d_t(A P0)=rate*h'(x), h=1 at the cuts, zero outside
    the plateau. Then A times the total parallel current there is
    -rate-lambda*k*r^(k-1)*S(e). The density is positive near the cuts.
    """
    energy = Q(5, 2)
    amp = Q(1, 1000)
    power = lambda j: [comb(j, i)*energy**(j-i)*(-delta)**i for i in range(j+1)]
    slope = mul([n], power(n-1)) if n else [0]
    theta = [1, 6*alpha, -6*alpha]
    f = [0]*k + [amp]
    ap0 = add([1], mul(f, slope))
    # Subtract the known force and mirror currents from the total current.
    total = add([-rate], mul(derivative(f), mul([-1], power(n))))
    mirror = mul([expansion], mul(theta, ap0))
    transport = add(total, mul([delta], ap0), mul([-1], mirror))
    endpoint_drop = delta - amp*(energy-delta)**n
    assert integral(transport) == endpoint_drop-rate-integral(mirror)
    assert integral(transport) <= endpoint_drop-rate
    return integral(transport)


class CrossingTests(unittest.TestCase):
    def test_single_track(self):
        for args in product(range(4, 7), range(4, 7), range(5, 8), range(5, 8),
                            (-3, -1, 0, 1, 7)):
            local_change(*args)
        self.assertEqual(local_change(5, 5, 7, 7, 1), Q(-294, 96577))

    def test_two_sections(self):
        offsets = (-Q(1, 2), 0, Q(1, 2))
        for args in product(range(5), range(1, 5), (-1, 0, 1), (0, 1, 2), offsets, offsets):
            tube_integral(*args)

    def test_equal_endpoints(self):
        for alpha in (-Q(1, 2), 0, Q(1, 2)):
            theta = [1, 6*alpha, -6*alpha]
            self.assertEqual(integral(add([1], mul([-1], theta))), -alpha)


if __name__ == "__main__":
    unittest.main()
