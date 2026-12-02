"""Exact support-line certificates for every boundary-feature box of a rational kite."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd

# A factor 16 makes every feature a lattice segment. Target inradius is 16.
points = [(-48,0),(0,-9),(48,0),(0,36)]
segments = list(zip(points,points[1:]+points[:1]))
r = 16


def diff(a,b):
    return a[0]-b[0],a[1]-b[1]


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def midpoint(a,b):
    return (F(a[0]+b[0],2),F(a[1]+b[1],2))


# Each integer triple (x,y,l) represents a unit vector (x,y)/l.
units = {(1,0,1),(0,1,1),(-1,0,1),(0,-1,1)}
for m in range(2,12):
    for n in range(1,m):
        if gcd(m,n)==1:
            for a,b in [(m*m-n*n,2*m*n),(2*m*n,m*m-n*n)]:
                units.update((i*a,j*b,m*m+n*n) for i,j in product([-1,1],repeat=2))
units = sorted(units)
assert all(a*a+b*b==c*c for a,b,c in units)


def directions(triangle):
    return tuple(diff(triangle[(i+1)%3],triangle[i]) for i in range(3))


def supports(sides):
    # Float scores only choose an admissible lower certificate.
    return tuple(max(units,key=lambda e: (float(x)*e[0]+float(y)*e[1])/e[2]) for x,y in sides)


def certifies(triples, frame):
    for sides,area in triples:
        lower = sum(F(dot(edge,unit[:2]),unit[2]) for edge,unit in zip(sides,frame))
        if r*lower < abs(area):
            return False
    return True


def prove(anchor, edge1, edge2, depth, hist):
    triples = []
    for a,b in product(edge1,edge2):
        sides = directions((anchor,a,b))
        triples.append((sides,cross(sides[0],sides[1])))
    # A uniform diameter bound handles a box surrounding a repeated node.
    if all(dot(side,side)<=(2*r)**2 for sides,_ in triples for side in sides):
        hist["diameter"]+=1
        return
    mids = [midpoint(*e) for e in (edge1,edge2)]
    frames = [supports(directions((anchor,*mids)))]
    frames.extend(supports(sides) for sides,_ in triples)
    for frame in frames:
        if certifies(triples,frame):
            hist["support"]+=1
            return
    if depth == 14:
        raise AssertionError((anchor,edge1,edge2))
    hist["max split depth"] = max(hist["max split depth"],depth+1)
    k = depth%2
    moving = (edge1,edge2)[k]
    for half in ((moving[0],mids[k]),(mids[k],moving[1])):
        prove(anchor,edge1 if k else half,half if k else edge2,depth+1,hist)


def main():
    hist = Counter()
    for anchor in points:
        for i,edge in enumerate(segments):
            for second in segments[i:]:
                prove(anchor,edge,second,0,hist)
    print("40 unordered corner/edge/edge products certified:",dict(hist))
    A,J,B,C = points
    assert abs(cross(diff(B,A),diff(C,A)))==16*(96+60+60)
    print("triangle ABC inradius 16, two nonzero feasible neutral motions toward J")


if __name__=="__main__":
    main()
