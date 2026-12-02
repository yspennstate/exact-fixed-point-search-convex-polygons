# Check the Hessian formula (eq:hessian in the paper: H_12 and det H) at generic shapes, H = Hessian of E in the speeds (u,v) along a, b.
# Taylor coefficient of t^2 along (u,v) is (1/2) (H11 u^2 + 2 H12 uv + H22 v^2).
import importlib.util, sys, io, contextlib
from mpmath import mp, mpf
spec = importlib.util.spec_from_file_location("qc", sys.argv[1]); qc = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(qc)
mp.dps = 60
for x, y in ((mpf(3), mpf(2)), (mpf('1.7'), mpf('4.1')), (mpf('2.5'), mpf('0.9'))):
    c2 = lambda u, v: qc.coeffs(x, y, mpf(u), mpf(v))[1][2]
    H11, H22 = 2 * c2(1, 0), 2 * c2(0, 1)
    H12 = c2(1, 1) - c2(1, 0) - c2(0, 1)
    det = H11 * H22 - H12**2
    f12 = -x*y*(x*y - 2)/(x + y)
    fdet = -(x*y*(x*y - 1)**2*(x**2 + x*y + y**2 + 1)) / ((x**2 + 1)*(y**2 + 1)*(x + y)**4) * ((x*y - 1)**3 + (x*y - 3)*(x + y)**2)
    print("x=%s y=%s H12=%s formula=%s | det=%s formula=%s | det/formula=%s H22=%s" % (
        mp.nstr(x, 3), mp.nstr(y, 3), mp.nstr(H12, 15), mp.nstr(f12, 15), mp.nstr(det, 15), mp.nstr(fdet, 15),
        mp.nstr(det / fdet, 15), mp.nstr(H22, 8)))
