# count_29_58_p3.py -- independent count of the non-cuspidal closed points of degree at most 9 on X_1(29) and
# X_1(58) over F_3 (Table 3 of the paper), which the histograms of task 4 do not include.
# For q = 3^e, e <= 9, we run through all elliptic curves E over F_q up to F_q-isomorphism (every j-invariant and
# every twist) and add #{P in E(F_q) of exact order N} / #Aut_{F_q}(E), which is the number of F_q-points of
# Y_1(N) for N >= 5; Moebius inversion then gives the closed points of each degree.  The result is compared with
# the counts of C58_C62/C58_X129/export_geometry.m (log C58_C62/logs/C58_geometry.log), computed from the zeta
# functions of J_1(58) (source) and J_1(29) (target).
import re
from fractions import Fraction
from sage.all import GF, EllipticCurve, moebius, divisors, gcd, pari, Integer

p, D, LEVELS = 3, 9, (29, 58)

def exact_order(N, n1, n2):
    # the number of elements of exact order N in Z/n1 x Z/n2
    return sum(moebius(N // e) * gcd(e, n1) * gcd(e, n2) for e in divisors(N))

def curves(q):
    # (n1, n2, #Aut) for every elliptic curve over F_q up to isomorphism, with E(F_q) = Z/n1 x Z/n2, n1 | n2
    F = GF(q, 'a')
    for j in F:
        E = EllipticCurve(j=j)
        if j == 0 or j == F(1728):
            Ts = [(T, len(T.automorphisms())) for T in E.twists()]
        else:
            Ts = [(E, 2), (E.quadratic_twist(), 2)]
        for T, a in Ts:
            inv = [Integer(x) for x in pari(T).ellgroup()]
            n1, n2 = (1, 1) if not inv else ((1, inv[0]) if len(inv) == 1 else (inv[1], inv[0]))
            yield n1, n2, a

points = {N: [] for N in LEVELS}
for e in range(1, D + 1):
    q = p**e
    acc = {N: Fraction(0) for N in LEVELS}
    total = Fraction(0)
    for n1, n2, a in curves(q):
        total += Fraction(1, int(a))
        for N in LEVELS:
            acc[N] += Fraction(int(exact_order(N, n1, n2)), int(a))
    assert total == q          # the curves over F_q, weighted by 1/#Aut, add up to q
    for N in LEVELS:
        assert acc[N].denominator == 1
        points[N].append(int(acc[N]))

closed = {}
for N in LEVELS:
    c = []
    for k in range(1, D + 1):
        s = sum(moebius(k // e) * points[N][e - 1] for e in divisors(k))
        assert s % k == 0
        c.append(int(s // k))
    closed[N] = c
    print("COUNT p=%d X_1(%d): points over F_{3^e}, e=1..9: %s ; closed points of degree 1..9: %s"
          % (p, N, points[N], c))

line = [l for l in open("C58_C62/logs/C58_geometry.log") if l.startswith("NONIC58_GEOMETRY_COUNTS_COMPLETE")][0]
source, target = [[int(x) for x in m.split(",")] for m in re.findall(r"\[([^\]]*)\]", line)[:2]]
print("ZETA C58_geometry.log: X_1(58) %s ; X_1(29) %s" % (source, target))
assert closed[58] == source and closed[29] == target
print("COUNT_29_58_P3_DONE agree=true")
