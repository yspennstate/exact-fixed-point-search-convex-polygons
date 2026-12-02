"""Exact Taylor coefficients for the polygon, in Q[y]/(10y^3-7y^2+2y-13)."""
from fractions import Fraction as F
from itertools import pairwise
import sympy as sp

y = sp.Symbol("y")
p = sp.Poly(10*y**3 - 7*y**2 + 2*y - 13, y, domain=sp.QQ)
lo, hi = F(1307484156, 10**9), F(1307484157, 10**9)
assert p.eval(lo) < 0 < p.eval(hi)
assert sp.discriminant(p.diff().as_expr(), y) < 0
assert p.is_irreducible


def reduce_field(expr):
    top, bot = sp.fraction(sp.cancel(expr))
    top = sp.Poly(top, y, domain=sp.QQ)
    bot = sp.Poly(bot, y, domain=sp.QQ)
    return ((top % p) * bot.invert(p) % p).as_expr()


def bounds(expr):
    """Rational range of its degree-two residue on the isolating interval."""
    reduced = sp.Poly(reduce_field(expr), y, domain=sp.QQ)
    low = high = F(0)
    for (power,), coefficient in reduced.terms():
        ends = [F(coefficient)*val**power for val in (lo, hi)]
        low += min(ends)
        high += max(ends)
    return low, high


def certify(name, value, lower, upper):
    low, high = bounds(value)
    assert F(lower) < low <= high < F(upper), (name, low, high)
    print(name, "in", (lower, upper), "residue:", reduce_field(value))


def rotate(v):
    return sp.Matrix([-v[1], v[0]])


def vec(x, y):
    return sp.Matrix([x, y])


def det(a, b):
    return rotate(a).dot(b)


def main():
    x = 2
    z = (x+y)/(x*y-1)
    A, B, C = vec(-x, 0), vec(y, 0), vec(x-y, 2*x*y)/(x*y-1)
    points = (A, B, C)
    lengths = (x+y, y+z, z+x)
    units = [(points[(i+1)%3]-points[i])/lengths[i] for i in range(3)]
    assert all(reduce_field(e.dot(e)-1) == 0 for e in units)
    assert reduce_field(det(B-A, C-A)-sum(lengths)) == 0

    gradients = [units[i-1]-units[i]-rotate(points[i-1]-points[(i+1)%3])
                 for i in range(3)]
    a = (rotate(gradients[0])/gradients[0][0]).applyfunc(reduce_field)
    b = (-rotate(gradients[1])/gradients[1][0]).applyfunc(reduce_field)
    for i, g in enumerate(gradients):
        for j, P in enumerate(points):
            if i != j:
                assert bounds(g.dot(P-points[i]))[0] > 0
    print("all six inward derivatives of perimeter minus twice area are positive")

    def jets(u, v):
        velocities = [u*a, v*b, vec(0, 0)]
        alpha, beta, gamma, delta = 0, -u*v*det(a,b), 0, 0
        derivatives = []
        for i, (e, length) in enumerate(zip(units, lengths)):
            d = velocities[(i+1)%3]-velocities[i]
            along = reduce_field(e.dot(d))
            across = reduce_field(det(e, d))
            derivatives.append(along)
            alpha += along
            beta += across**2/(2*length)
            gamma -= along*across**2/(2*length**2)
            delta += (4*along**2-across**2)*across**2/(8*length**3)
        alpha -= det(u*a, B-C) + det(v*b, C-A)
        assert reduce_field(alpha) == 0
        # Derivative of the side-length weighted vertex formula for the incenter.
        center = vec(0, 1)
        center_velocity = sum((lengths[(i+1)%3]*velocities[i]
                               + derivatives[(i+1)%3]*(points[i]-center)
                               for i in range(3)),vec(0, 0))/sum(lengths)
        return [reduce_field(c) for c in (beta, gamma, delta)],center_velocity.applyfunc(reduce_field)

    first, ca = jets(1, 0)
    second, cb = jets(0, 1)
    both, _ = jets(1, 1)
    aa, bb = first[0], second[0]
    ab = reduce_field(both[0]-aa-bb)
    assert reduce_field(4*aa*bb-ab**2) == 0
    h = reduce_field(-ab/(2*bb))
    null, _ = jets(1, h)
    assert null[0] == 0
    certify("coefficient of v^2",bb,"0.2932","0.2934")
    certify("kernel slope",h,"0.8288","0.8291")
    certify("cubic coefficient",null[1],"0.0774","0.0776")
    assert bounds(det(ca, cb))[0] > 0 or bounds(det(ca, cb))[1] < 0
    print("center Jacobian determinant, exact:", reduce_field(det(ca,cb)))
    assert reduce_field(det(ca, C-B)) == reduce_field(det(cb, C-A)) == 0
    print("each center velocity is parallel to its opposite fixed edge")
    print("root bracket", lo, hi)


if __name__ == "__main__":
    main()
