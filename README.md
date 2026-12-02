# Four orders for exact fixed-point search on convex polygons

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24754838

Let D be a convex polygon and let tau(D) be the largest inradius of a triangle contained in D. For set-valued maps
whose values contain disks of radius r with Lipschitz centres, r = tau(D) is the threshold for the existence of a
fixed point. Let Q_D(eta) be the number of membership questions "is x in F(x)?" needed to find an exact fixed point
when r = tau(D) + eta. If D is not a triangle, Q_D(eta) is of order log(1/eta), eta^(-1/2), eta^(-1) or eta^(-7/6),
and the order is read off from the second- and third-order behaviour of the inradius at the triangles of largest
inradius in D. All four orders occur. A quadrilateral has one of the first three orders, and each of them occurs on
quadrilaterals; the order eta^(-7/6) needs at least five corners and occurs on a pentagon. For each m, the m-gons
with the order eta^(-7/6) form a set of measure zero.

The model is that of "Exact fixed-point search with a membership oracle at the critical radius",
https://doi.org/10.5281/zenodo.24708141 (https://github.com/yspennstate/exact-fixed-point-search-critical-radius).

Contents

- `paper/main.tex`, `paper/main.pdf`: the paper.
- `code/`: the computer checks of the section "Computer checks", with their outputs.
  - `check_singular_shapes.py` (output `singular_shapes.txt`): exact rational-function identities of Lemma 4.3 -
    the Hessian formula (3), the identity (4) and the sign of the quartic coefficient at d = 0. Uses SymPy.
  - `check_kite.py` (output `kite.txt`): tau(K) <= 16 for the kite of Proposition 8.4, in exact rational
    arithmetic. Uses only the standard library.
  - `check_cubic.py` (output `cubic.txt`): the quantities beta, h and Q_3(1, h) of Theorem 9.1(1), exactly in
    Q[y]/(10y^3 - 7y^2 + 2y - 13), with rational enclosures. Uses SymPy.
  - `quartic_check.py`, `cubic_norm_check.py`, `hessian_generic_check.py`, `cubic_example_check.py` (outputs
    `*.out`): independent floating-point recomputations in mpmath at 60 to 120 digits. They are not used in the
    proofs. The last three take the path of `quartic_check.py` as their argument, for example
    `python cubic_norm_check.py quartic_check.py`.

The three exact checks are the only computer-assisted steps of the proofs. They were run with Python 3.13,
SymPy 1.13.1 and mpmath 1.3.0; `check_cubic.py` needs Python 3.10 or later. Run each one from the `code` folder,
for example `python check_kite.py`.
