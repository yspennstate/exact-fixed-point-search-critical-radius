"""Exact check of the constants in the 3-4-5 example.

Triangle with vertices (0,0), (4,0), (0,3), L = 1. Every geometric constant is
computed from the vertices in rational arithmetic; the side lengths and the facet
normals of this triangle are rational, which the helper qsqrt checks. Square roots
that are not rational (b and beta) are handled by comparing squares of nonnegative
quantities, so every comparison is exact.
"""
from fractions import Fraction as Q
from math import comb, isqrt


def qsqrt(x):
    """Exact square root of a rational perfect square."""
    x = Q(x)
    p, q = isqrt(x.numerator), isqrt(x.denominator)
    assert p * p == x.numerator and q * q == x.denominator, "not a rational square"
    return Q(p, q)


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


n = 2
P = [(Q(0), Q(0)), (Q(4), Q(0)), (Q(0), Q(3))]
L = Q(1)
M = 2 * L

# Side i is opposite vertex i.
side = [qsqrt(dot(sub(P[(i + 1) % 3], P[(i + 2) % 3]), sub(P[(i + 1) % 3], P[(i + 2) % 3]))) for i in range(3)]
perim = sum(side)
semi = perim / 2
area = abs((P[1][0] - P[0][0]) * (P[2][1] - P[0][1]) - (P[2][0] - P[0][0]) * (P[1][1] - P[0][1])) / 2
tau = area / semi                                   # inradius
incenter = tuple(sum(side[i] * P[i][k] for i in range(3)) / perim for k in range(2))
R = max(side)                                       # diameter of a triangle = longest side
h = min(2 * area / s for s in side)                 # smallest altitude
rho0 = min(semi - s for s in side)                  # smallest tangent length


def outward_normal(i):
    a, b = P[(i + 1) % 3], P[(i + 2) % 3]
    d = sub(b, a)
    m = (d[1] / side[i], -d[0] / side[i])
    if dot(m, sub(P[i], a)) > 0:                    # point away from the opposite vertex
        m = (-m[0], -m[1])
    return m


normals = [outward_normal(i) for i in range(3)]
sigma2 = min(dot(sub(normals[i], normals[j]), sub(normals[i], normals[j])) for i in range(3) for j in range(i + 1, 3))
H = 1 + R / tau

print("sides", [str(s) for s in side], " area", area, " tau", tau, " incenter", tuple(str(c) for c in incenter))
print("R", R, " h", h, " rho0", rho0, " sigma^2", sigma2, " H", H)
assert (tau, R, h, rho0, sigma2, H) == (1, 5, Q(12, 5), 1, 2, 6)
assert incenter == (1, 1)

e = Q(1, 400)
b2 = 2 * e / tau                                    # b = sqrt(b2)

# (edgecond): R b < tau  and  e + (R/h)(R b + e) < rho0
c1 = (R * R * b2 < tau * tau)
rhs = rho0 - e - (R / h) * e
c2 = rhs > 0 and ((R / h) * R) ** 2 * b2 < rhs ** 2
print("edgecond: R b < tau:", c1, "  e + (R/h)(Rb+e) < rho0:", c2)

delta = Q(1, 10**9)
beta2 = 2 * H * delta / tau
# (deltacond): H delta < tau, 2 beta < sigma, (n-1)(R/h)(H delta + R beta) + M R delta / tau <= e
d1 = H * delta < tau
d2 = 4 * beta2 < sigma2
k1 = (n - 1) * (R / h)
rhs3 = e - k1 * H * delta - M * R * delta / tau
d3 = rhs3 >= 0 and (k1 * R) ** 2 * beta2 <= rhs3 ** 2
print("deltacond: H delta < tau:", d1, "  2 beta < sigma:", d2, "  edge budget <= e:", d3)

# List size, shells form.
k = tau / (R * (1 + M))
a = R * delta / tau
J = 0
while a * 2**J < R:
    J += 1
inner = (1 + 2 / k) ** n
shell = (1 + 4 / k) ** n
total = 1 + inner + J * shell
print("k =", k, " a =", a, " J =", J)
print("shell bound: 1 + %s + %d * %s = %s" % (inner, J, shell, total))
assert total == 112592

# Grid form, for comparison.
m = -(-(n * R * (1 + M)) // delta)                  # ceiling
print("grid bound: 1 + C(m+n, n) with m =", m, ":", 1 + comb(int(m) + n, n))

assert all([c1, c2, d1, d2, d3])
print("all conditions hold")
