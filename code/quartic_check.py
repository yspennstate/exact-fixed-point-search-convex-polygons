# Independent check of the symmetric-case quartic sign (two-vertex calculation, Lemma on two vertices in the paper).
# Direct: E(t) = perimeter - twice signed area along A+t a, B+t b, Taylor coefficients by exact power-series
# arithmetic on sqrt of the quadratic |edge(t)|^2, at 120 digits. Does not use the side expansion of check_singular_shapes.py.
from mpmath import mp, mpf, polyroots, sqrt
mp.dps = 120
N = 7

def ser_sqrt(c0, c1, c2, n=N):
    # power series of sqrt(c0 + c1 t + c2 t^2), c0 > 0
    p = [c0, c1, c2] + [mpf(0)] * (n - 3)
    s = [sqrt(c0)] + [mpf(0)] * (n - 1)
    for k in range(1, n):
        acc = p[k] - sum(s[i] * s[k - i] for i in range(1, k))
        s[k] = acc / (2 * s[0])
    return s

def coeffs(x, y, sa, sb):
    z = (x + y) / (x * y - 1)
    A = (-x, mpf(0)); B = (y, mpf(0)); C = ((x - y) / (x * y - 1), 2 * x * y / (x * y - 1))
    a = ((x - y - (x + y) / z**2) / 2, mpf(1)); b = ((y - x - (x + y) / z**2) / 2, mpf(-1))
    va = (sa * a[0], sa * a[1]); vb = (sb * b[0], sb * b[1]); vc = (mpf(0), mpf(0))
    P = [A, B, C]; V = [va, vb, vc]
    L = [mpf(0)] * N
    for i, j in ((0, 1), (1, 2), (2, 0)):
        d0 = (P[j][0] - P[i][0], P[j][1] - P[i][1]); w = (V[j][0] - V[i][0], V[j][1] - V[i][1])
        c0 = d0[0]**2 + d0[1]**2; c1 = 2 * (d0[0] * w[0] + d0[1] * w[1]); c2 = w[0]**2 + w[1]**2
        s = ser_sqrt(c0, c1, c2)
        L = [L[k] + s[k] for k in range(N)]
    # twice signed area (counterclockwise A,B,C): (B-A) x (C-A), each point linear in t
    def cross_poly(p0, p1, q0, q1):  # (p0 + t p1) x (q0 + t q1)
        return [p0[0]*q0[1]-p0[1]*q0[0], p0[0]*q1[1]-p0[1]*q1[0]+p1[0]*q0[1]-p1[1]*q0[0], p1[0]*q1[1]-p1[1]*q1[0]]
    BA0 = (B[0]-A[0], B[1]-A[1]); BA1 = (vb[0]-va[0], vb[1]-va[1])
    CA0 = (C[0]-A[0], C[1]-A[1]); CA1 = (vc[0]-va[0], vc[1]-va[1])
    A2 = cross_poly(BA0, BA1, CA0, CA1) + [mpf(0)] * (N - 3)
    return z, [L[k] - A2[k] for k in range(N)]

# z: unique positive root of R(z)=z^6-3z^4-4z^2-1  (w=z^2 root of w^3-3w^2-4w-1)
w = max(r.real for r in polyroots([1, -3, -4, -1], maxsteps=200, extraprec=200) if abs(r.imag) < mpf(10)**-50)
z = sqrt(w)
x = z**3 / (1 + z**2)   # d=0
zz, E = coeffs(x, x, mpf(1), mpf(1))
print("w=z^2 =", mp.nstr(w, 30), " z =", mp.nstr(z, 30), " z recomputed =", mp.nstr(zz, 30))
for k in range(5):
    print("coef t^%d =" % k, mp.nstr(E[k], 25))
print("closed form of the quartic z(160z^4-595z^2-214)/4 =", mp.nstr(z * (160 * z**4 - 595 * z**2 - 214) / 4, 25))
# sanity: a nonsymmetric control shape, check t^0,t^1 vanish (neutral) for arbitrary x,y
zc, Ec = coeffs(mpf(3), mpf(2), mpf(1), mpf('0.7'))
print("control x=3,y=2: t^0, t^1 =", mp.nstr(Ec[0], 10), mp.nstr(Ec[1], 10))
