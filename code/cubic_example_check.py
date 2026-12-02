# Independent check of check_cubic.py without sympy: x=2, y the real root of 10y^3-7y^2+2y-13.
# Uses coeffs() from quartic_check.py (direct power series of perimeter minus twice area, no edge-expansion formula).
import importlib.util, sys, io, contextlib
from mpmath import mp, mpf, polyroots
spec = importlib.util.spec_from_file_location("qc", sys.argv[1]); qc = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(qc)
mp.dps = 120
coeffs = qc.coeffs
x = mpf(2)
y = [r.real for r in polyroots([10, -7, 2, -13], maxsteps=200, extraprec=200) if abs(r.imag) < mpf(10)**-50][0]
print("y =", mp.nstr(y, 20))
c2 = lambda u, v: coeffs(x, y, u, v)[1][2]
aa, bb = c2(1, 0), c2(0, 1); ab = c2(1, 1) - aa - bb
h = -ab / (2 * bb)
_, E = coeffs(x, y, mpf(1), h)
print("4aa*bb-ab^2 =", mp.nstr(4*aa*bb - ab**2, 5))
print("bb =", mp.nstr(bb, 20), " residue value:", mp.nstr(-mpf(89)*y**2/25 + mpf(653)*y/250 + mpf(741)/250, 20))
print("h  =", mp.nstr(h, 20), " residue value:", mp.nstr(4*y**2/13 + 12*y/65 + mpf(4)/65, 20))
print("E2 along kernel =", mp.nstr(E[2], 5))
print("E3 =", mp.nstr(E[3], 20), " residue value:", mp.nstr(448*y**2/4225 - 1204*y/21125 - mpf(618)/21125, 20))
print("E4 =", mp.nstr(E[4], 20))
