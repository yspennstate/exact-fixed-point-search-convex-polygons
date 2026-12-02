"""Quadratic and higher coefficients on the singular two-vertex shape locus."""
from fractions import Fraction as F
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1]


def cross(a, b):
    return a[0]*b[1] - a[1]*b[0]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def mul(v, c):
    return v[0]*c, v[1]*c


def verify_full_hessian():
    x,y = sp.symbols("x y", positive=True)
    z = (x+y)/(x*y-1)
    pts = [(-x,0),(y,0),((x-y)/(x*y-1),2*x*y/(x*y-1))]
    lengths = (x+y,y+z,z+x)
    edges = [mul(sub(pts[(i+1)%3],pts[i]),1/lengths[i]) for i in range(3)]
    a,b = ((x-y-(x+y)/z**2)/2,1), ((y-x-(x+y)/z**2)/2,-1)
    def second(u,v):
        velocities = mul(a,u),mul(b,v),(0,0)
        value = -2*u*v*cross(a,b)
        first = -cross(velocities[0],sub(pts[1],pts[2]))-cross(velocities[1],sub(pts[2],pts[0]))
        for i,(e,L) in enumerate(zip(edges,lengths)):
            diff = sub(velocities[(i+1)%3],velocities[i])
            first += dot(e,diff)
            value += cross(e,diff)**2/L
        assert sp.factor(first) == 0
        return sp.factor(value)
    aa,bb = second(1,0),second(0,1)
    ab = sp.factor((second(1,1)-aa-bb)/2)
    assert sp.factor(ab + x*y*(x*y-2)/(x+y)) == 0
    H = (x*y-1)**3 + (x*y-3)*(x+y)**2
    factor = -x*y*(x*y-1)**2*(x*x+x*y+y*y+1)/((x*x+1)*(y*y+1)*(x+y)**4)
    assert sp.factor(aa*bb-ab**2-factor*H) == 0
    print("general mixed Hessian =", ab)
    print("general determinant = positive factor times -[(xy-1)^3+(xy-3)(x+y)^2]")
    assert aa.subs({x:2,y:1}) > 0 and bb.subs({x:2,y:1}) > 0 and ab.subs({x:2,y:1}) == 0
    print("rational example x=2,y=1: Hessian diagonal", aa.subs({x:2,y:1}), bb.subs({x:2,y:1}))


def main():
    zsym, dsym = sp.symbols("z d")
    R = zsym**6 - 3*zsym**4 - 4*zsym**2 - 1
    field = MonogenicFiniteExtension(sp.Poly(dsym**2-R, dsym, domain=sp.QQ.frac_field("z")))
    z, d, one, zero = field.convert(zsym), field.generator, field.one, field.zero
    x = (z**3+d)/(1+z**2)
    y = (z**3-d)/(1+z**2)
    assert (x+y)/(x*y-1) == z
    a, b = ((d-z)/(1+z**2),one), ((-d-z)/(1+z**2),-one)
    points = [(-x,zero),(y,zero),((x-y)/(x*y-1),2*x*y/(x*y-1))]
    lengths = x+y,y+z,z+x
    edges = [mul(sub(points[(i+1)%3],points[i]),one/lengths[i]) for i in range(3)]

    def coefficients(u,v):
        velocities = mul(a,u),mul(b,v),(zero,zero)
        q2,q3,q4 = -u*v*cross(a,b),zero,zero
        for i,(e,l) in enumerate(zip(edges,lengths)):
            dif = sub(velocities[(i+1)%3],velocities[i])
            p,q = dot(e,dif),cross(e,dif)
            q2 += q**2/(2*l)
            q3 -= p*q**2/(2*l**2)
            q4 += (4*p**2-q**2)*q**2/(8*l**3)
        return q2,q3,q4

    aa,bb = coefficients(one,zero)[0],coefficients(zero,one)[0]
    ab = coefficients(one,one)[0]-aa-bb
    assert 4*aa*bb == ab**2
    h = -ab/(2*bb)
    q2,q3,q4 = coefficients(one,h)
    assert q2 == zero
    # The norm to Q(z) eliminates the choice of the square root d.
    expr = field.to_sympy(q3)
    conj = field.convert(expr.xreplace({dsym:-dsym}))
    norm = sp.factor(field.to_sympy(q3*conj))
    expected = -(2*zsym**2+1)**2*R/(zsym**6*(zsym**2+1)**2*(3*zsym**2+1))
    assert sp.factor(norm-expected) == 0
    print("norm of cubic coefficient =", norm, flush=True)
    # On the symmetric locus d=0 use the symmetric null speed and reduce mod R.
    alt4 = field.to_sympy(coefficients(one,one)[2]).subs(dsym,0)
    num,den = map(lambda a:sp.Poly(a,zsym,domain=sp.QQ),sp.fraction(sp.cancel(alt4)))
    poly = sp.Poly(R,zsym,domain=sp.QQ)
    reduced = (num*den.invert(poly)%poly).as_expr()
    assert sp.factor(reduced-zsym*(160*zsym**4-595*zsym**2-214)/4) == 0
    lo,hi = F(2012192172,10**9),F(2012192173,10**9)
    assert R.subs(zsym,lo)<0<R.subs(zsym,hi)
    assert 160*hi**4-595*lo**2-214 < 0
    # In this shape the cubic vanishes by reflection.
    alt3 = sp.cancel(field.to_sympy(coefficients(one,one)[1]).subs(dsym,0))
    assert sp.Poly(sp.fraction(alt3)[0],zsym) % poly == sp.Poly(0,zsym,domain=sp.QQ)
    print("symmetric pure-kernel quartic =",sp.factor(reduced),flush=True)


if __name__ == "__main__":
    verify_full_hessian()
    main()
