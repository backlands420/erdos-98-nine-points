"""Exact checker, Erdos #98. Coordinates in Q(sqrt p, sqrt q); only rational arithmetic (no floats)."""
from fractions import Fraction as Q
from itertools import combinations as C
class K:
    """a + b*sqrt(p) + c*sqrt(q) + d*sqrt(pq); p, q, pq not squares, so the representation is unique."""
    def __init__(s, v, p, q): s.v, s.p, s.q = tuple(map(Q, v)), p, q
    def __add__(s, o): return K([x + y for x, y in zip(s.v, o.v)], s.p, s.q)
    def __sub__(s, o): return K([x - y for x, y in zip(s.v, o.v)], s.p, s.q)
    def __mul__(s, o):
        a, b, c, d = s.v; e, f, g, h = o.v; p, q = s.p, s.q
        return K([a*e + p*b*f + q*c*g + p*q*d*h, a*f + b*e + q*(c*h + d*g),
                  a*g + c*e + p*(b*h + d*f), a*h + d*e + b*g + c*f], p, q)
    def zero(s): return not any(s.v)
    def __eq__(s, o): return s.v == o.v
    def __hash__(s): return hash(s.v)
def report(P):
    """returns (distinct distances, collinear triples, concyclic quadruples)"""
    d2 = lambda a, b: (a[0]-b[0])*(a[0]-b[0]) + (a[1]-b[1])*(a[1]-b[1])
    mult = {}
    for a, b in C(P, 2):
        r = d2(a, b); assert not r.zero(), "repeated point"; mult[r] = mult.get(r, 0) + 1
    cross = lambda a, b, c: (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])
    col = sum(cross(*t).zero() for t in C(P, 3))
    def conc(a, b, c, d):
        (x, y), (z, w), (u, v) = [(t[0]-d[0], t[1]-d[1]) for t in (a, b, c)]
        r, s, t = x*x + y*y, z*z + w*w, u*u + v*v
        return x*(w*t - s*v) - y*(z*t - s*u) + r*(z*v - w*u)
    cyc = sum(conc(*t).zero() for t in C(P, 4))
    return len(mult), col, cyc, sorted(mult.values(), reverse=True)
def pts(L, p, q): return [(K(x, p, q), K(y, p, q)) for x, y in L]
def F(a, b, den): return [Q(a, den), 0, 0, Q(b, den)]        # (a + b sqrt(pq))/den
def G(a, b, den): return [0, Q(a, den), Q(b, den), 0]        # (a sqrt p + b sqrt q)/den
def build(data, p=2, q=3): return pts([(F(*x), G(*y)) for x, y in data], p, q)
def c3(Z, p, q):
    """three concentric copies under rotation by 120 degrees; needs q = 3 or p = 3"""
    s3 = K([0, 1, 0, 0] if p == 3 else [0, 0, 1, 0], p, q); h = K([Q(1, 2), 0, 0, 0], p, q); O = K([0]*4, p, q)
    out = []
    for x, y in build(Z, p, q):
        out += [(x, y), (O - h*x - h*s3*y, h*s3*x - h*y), (O - h*x + h*s3*y, O - h*s3*x - h*y)]
    return out
O = (0, 0, 1); I = (1, 0, 1)
P5 = build([(O, O), (O, O)])[:1] + pts([([0,0,Q(1,2),0],[Q(1,2),0,0,0]), ([0,0,Q(1,2),0],[Q(-1,2),0,0,0]), ([-1,0,0,0],[0]*4), ([Q(-1,2),0,0,0],[1,0,Q(1,2),0])], 2, 3)
P8 = build([(O, O), (I, O), ((1,0,2), (0,-1,2)), ((3,-1,6), (3,1,6)), ((-3,-2,6), (0,-1,6)), ((1,0,2), (2,1,2)), ((3,1,3), (0,-1,3)), ((-3,-1,6), (3,1,6))])
P9 = c3([(I, O), ((2,1,4), (1,2,4)), ((2,-1,4), (1,2,4))], 2, 3)
P10 = build([(O, O), (I, O), ((1,0,2), (0,1,2)), ((1,0,2), (0,-1,2)), ((2,1,2), (1,0,2)), ((0,1,2), (-1,0,2)), ((1,1,2), (1,-1,2)), ((1,1,2), (-1,-1,2)), ((-1,1,2), (-1,-1,2)), ((3,1,2), (1,-1,2))])
# triangular lattice examples, basis (1,0),(1/2,sqrt3/2)
lat = lambda L: build([((2*a + b, 0, 2), (0, b, 2)) for a, b in L])
P6 = lat([(-2,0),(0,2),(-3,4),(-1,0),(-3,3),(1,1)])
P7 = lat([(-3,2),(3,-1),(-2,1),(3,-2),(4,-2),(0,5),(0,4)])
P12 = c3([(I, O), ((-3,0,4), (-3,2,4)), ((-4,1,4), (-2,1,4)), ((0,-1,4), (2,-1,4))], 3, 5)
if __name__ == "__main__":
    # controls: the checker must reject these
    sq = build([(O, O), (I, O), (O, (0,0,1))][:2]) + pts([([0]*4, [1,0,0,0]), ([1,0,0,0], [1,0,0,0])], 2, 3)
    assert report(sq)[:3] == (2, 0, 1)                       # square: 2 distances, concyclic
    assert report(lat([(0,0),(1,0),(2,0)]))[1] == 1          # collinear triple
    hexa = lat([(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]); assert report(hexa)[0] == 3 and report(hexa)[2] == 15
    for name, P in (("n=5", P5), ("n=6", P6), ("n=7", P7), ("n=8", P8), ("n=9", P9), ("n=10", P10), ("n=12", P12)):
        k, col, cyc, m = report(P)
        print(f"{name}: points {len(set((x.v, y.v) for x, y in P))}, distinct distances {k}, collinear triples {col}, concyclic quadruples {cyc}, multiplicities {m}")
