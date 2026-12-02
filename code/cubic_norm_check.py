# Independent check of the identity for the cubic coefficient (eq:cubicnorm in the paper): C3(d) C3(-d) = -(2z^2+1)^2 R(z) / (z^6 (z^2+1)^2 (3z^2+1)),
# at sample z, by direct power series of E along the kernel ray (reuses coeffs() from quartic_check.py, which does
# not use the side expansion of check_singular_shapes.py). Kernel slope h found from the direct quadratic coefficients.
import importlib.util, sys
from mpmath import mp, mpf, sqrt
spec = importlib.util.spec_from_file_location("qc", sys.argv[1]); qc = importlib.util.module_from_spec(spec)
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(qc)
mp.dps = 120
coeffs = qc.coeffs

def c2(x, y, u, v):
    return coeffs(x, y, u, v)[1][2]

def kernel_c3(z, d):
    x = (z**3 + d) / (1 + z**2); y = (z**3 - d) / (1 + z**2)
    aa = c2(x, y, mpf(1), mpf(0)); bb = c2(x, y, mpf(0), mpf(1)); ab = c2(x, y, mpf(1), mpf(1)) - aa - bb
    h = -ab / (2 * bb)
    _, E = coeffs(x, y, mpf(1), h)
    return aa, bb, ab, h, E

for z in (mpf('2.3'), mpf(3), mpf('4.7')):
    R = z**6 - 3*z**4 - 4*z**2 - 1
    d = sqrt(R)
    out = []
    for s in (1, -1):
        aa, bb, ab, h, E = kernel_c3(z, s * d)
        out.append(E[3])
        print("z=%s d=%s: 4aa*bb-ab^2=%s h=%s E2=%s E3=%s" % (mp.nstr(z, 5), "+" if s > 0 else "-",
              mp.nstr(4*aa*bb - ab**2, 5), mp.nstr(h, 12), mp.nstr(E[2], 5), mp.nstr(E[3], 15)))
    rhs = -(2*z**2 + 1)**2 * R / (z**6 * (z**2 + 1)**2 * (3*z**2 + 1))
    print("   product=%s  formula(3)=%s" % (mp.nstr(out[0] * out[1], 25), mp.nstr(rhs, 25)))
