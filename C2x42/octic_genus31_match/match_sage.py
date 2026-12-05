# The 28 sums of two quartic points among the 44 cases left by the tests a)-c) on X_1(2,42), matched with the
# representatives of the octic repository on which A_11 was tested on the genus-31 quotient Z
# (octic_torsion, C2x42/sieve_C242_genus31_remaining.m, whose input is the file copied to
# C2x42/data/octic_genus31_match/M2N42_full_Aut_representative_supports.m).
# Works from the coordinates (b,c) of the Tate normal form over F_{5^4}: two sums of quartic points are identified
# when one of the 36 level automorphisms (E,P,Q) -> (E,S_i,S_j+2uQ), S_1=P, S_2=21Q, S_3=P+21Q, maps one to the other.
# Also checks that h(E,P,Q) = (E,P+21Q,Q) fixes exactly one of these representatives.
# Run from the repository root: python3 C2x42/octic_genus31_match/match_sage.py   (Sage's python)
import ast
import hashlib
from collections import Counter
from pathlib import Path
from sage.all import GF, PolynomialRing, EllipticCurve

DATA = Path('C2x42/data')
OCTIC_COPY = DATA / 'octic_genus31_match/M2N42_full_Aut_representative_supports.m'
OCTIC_SHA256 = 'cf994c291fd12454ce2c58737e8abe0e057fc6bf9c50e81d466e5dd9ec76f19f'


def parse(path):
    s = Path(path).read_text()
    s = s.replace('[*', '[').replace('*]', ']').replace('true', 'True').replace('false', 'False')
    return ast.literal_eval(s)


# ---- the stored data
assert hashlib.sha256(OCTIC_COPY.read_bytes()).hexdigest() == OCTIC_SHA256
lin = parse(DATA / 'filter_quotient14_linear_arithmetic.txt')
modulus = {r[0]: r[1] for r in lin[1]}[4]
reps = [r[2] for r in lin[2] if r[0] == 4]        # the 5 first points of degree 4 (orbit representatives)
second = [r[2] for r in lin[3] if r[0] == 4]      # the 126 closed points of degree 4, in the order of the descriptors
assert len(reps) == 5 and [r[1] for r in lin[3] if r[0] == 4] == list(range(1, 127))
full4 = parse(DATA / 'M2N42_D9_direct_full4_arithmetic.txt')
assert full4[0] == 4 and full4[1] == modulus and [r[1] for r in full4[8]] == reps
cases = parse(DATA / 'cyclic21_filter/filter_arithmetic.txt')[3]
assert len(cases) == 44
octic = parse(OCTIC_COPY)
assert {r[0]: r[1] for r in octic[0]}[4] == modulus

types = Counter(tuple([d[1]] if d[0] == 1 else [d[1], d[3]]) for d in cases)
print('TYPES_OF_THE_44', sorted(types.items()))

# ---- arithmetic over F_{5^4}
R = PolynomialRing(GF(5), 'x')
x = R.gen()
f = sum(GF(5)(a) * x**i for i, a in enumerate(modulus))
assert f.is_irreducible()
F = GF(5**4, 'z', modulus=f)
z = F.gen()


def elt(cs):
    return sum(F(a) * z**i for i, a in enumerate(cs))


def coeffs(a):
    l = [int(t) for t in a.polynomial().list()]
    return l + [0] * (4 - len(l))


def closed_point(b, c):
    """The closed point of (b,c): the least coefficient vector in its Frobenius orbit, and its degree."""
    keys = set(tuple(coeffs(b**(5**k)) + coeffs(c**(5**k))) for k in range(4))
    return min(keys), len(keys)


def curve(b, c):
    E = EllipticCurve(F, [0, c, 0, b * (1 - b - c), 0])
    P, Q = E(0, 0), E(b, b)
    assert P.order() == 2 and Q.order() == 42 and 21 * Q != P
    return E, P, Q


def tate(E, P1, Q1):
    """(b,c) of the Tate normal form of (E,P1,Q1), for E: y^2 = x^3 + a2 x^2 + a4 x and P1 a point of order 2."""
    a = E.a_invariants()
    assert a[0] == 0 and a[2] == 0 and P1[1] == 0
    u, v = Q1[0] - P1[0], Q1[1]
    return u**3 / v**2, (a[1] + 3 * P1[0]) * u**2 / v**2


# the level automorphisms, as the images (p1,p2), (q1,q2) of P and Q in the basis P, Q of Z/2 x Z/42
S = {1: (1, 0), 2: (0, 21), 3: (1, 21)}
AUT = [((i, j, u), S[i], (S[j][0], (S[j][1] + 2 * u) % 42))
       for i in (1, 2, 3) for j in (1, 2, 3) if i != j for u in (1, 2, 4, 5, 8, 10)]
assert len(AUT) == 36
H = ('h', (1, 21), (0, 1))                        # h(E,P,Q) = (E,P+21Q,Q)


def image(key, g):
    E, P, Q = curve(elt(key[:4]), elt(key[4:]))
    (p1, p2), (q1, q2) = g[1], g[2]
    P1, Q1 = p1 * P + p2 * Q, q1 * P + q2 * Q
    assert P1.order() == 2 and Q1.order() == 42 and 21 * Q1 != P1
    return closed_point(*tate(E, P1, Q1))[0]


def point(key):
    return closed_point(elt(key[:4]), elt(key[4:]))


def pair(k1, k2):
    return tuple(sorted([k1, k2]))


# ---- the closed points of degree 4: 126 distinct ones, the union of the orbits of the 5 representatives
points = []
for key in second:
    k, deg = point(key)
    curve(elt(key[:4]), elt(key[4:]))
    assert deg == 4
    points.append(k)
assert len(set(points)) == 126
first = [point(k)[0] for k in reps]
orbits = [set(image(k, g) for g in AUT) for k in reps]
assert sum(len(o) for o in orbits) == 126 and set().union(*orbits) == set(points)
print('QUARTIC_POINTS 126 orbit_sizes', [len(o) for o in orbits])

# ---- the octic representatives of sums of two quartic points, read in the same numbering
octic_pairs = {}
for idx, desc, supp in octic[1]:
    if desc[0] == 2:
        (d1, k1), (d2, k2) = supp
        assert d1 == d2 == 4
        _, _, i, _, j = desc
        octic_pairs[idx] = (desc, pair(point(k1)[0], point(k2)[0]), k1, k2)
        assert octic_pairs[idx][1] == pair(first[i - 1], points[j - 1]), idx
print('OCTIC_PAIR_REPRESENTATIVES', len(octic_pairs))

# ---- the 28 pairs among the 44
matched = {}
for d in cases:
    if d[0] != 2 or d[3] != 4:
        continue
    assert d[1] == 4
    _, _, i, _, j = d
    k1, k2 = reps[i - 1], second[j - 1]
    orbit = {g[0]: pair(image(k1, g), image(k2, g)) for g in AUT}
    hits = [idx for idx, v in octic_pairs.items() if v[1] in orbit.values()]
    assert len(hits) == 1, (d, hits)
    witness = next(g for g, v in orbit.items() if v == octic_pairs[hits[0]][1])
    matched[tuple(d)] = hits[0]
    print('PAIR', d, 'octic_representative', hits[0], 'automorphism_(i,j,u)', witness)
assert len(matched) == 28
representatives = sorted(set(matched.values()))
print('OCTIC_REPRESENTATIVES', len(representatives), representatives)

# ---- the representatives fixed by h
fixed = []
for idx in representatives:
    desc, key, k1, k2 = octic_pairs[idx]
    if pair(image(k1, H), image(k2, H)) == key:
        fixed.append(idx)
        print('H_FIXES', idx, desc, 'swaps_the_two_points', image(k1, H) == point(k2)[0])
print('C242_OCTIC_GENUS31_MATCH_PASS pairs=28 representatives=%d h_fixed=%s' % (len(representatives), fixed))
