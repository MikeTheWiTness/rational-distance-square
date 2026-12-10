# Run with `sage -python check-rank-two-elliptic-decomposition.py`.
from pathlib import Path
from runpy import run_path

from sage.all import EllipticCurve, PolynomialRing, QQ


parameters = PolynomialRing(QQ, names=("t", "e", "p"))
t, e, p = parameters.gens()
relation = t * e**2 - t**2 + p**2
polynomials = PolynomialRing(parameters, "z")
z = polynomials.gen()

F = (z - e) ** 2 - 4 * t
H = t * (z + e) ** 2 + 4 * p**2
G = (
    t * (2 * p + e**2) * z**2
    + 2 * e * (t**2 + p**2) * z
    + t * (e**4 - 2 * p * e**2 + 8 * p**2)
)
assert all(
    (G - p * (t - p) * F - (t + p) * H)[j].reduce([relation]) == 0
    for j in range(3)
)


def quartic_invariants(f):
    coefficients = f.list() + [0] * (5 - len(f.list()))
    a, b, c, d, e0 = coefficients[::-1]
    invariant_i = 12 * a * e0 - 3 * b * d + c**2
    invariant_j = 72 * a * c * e0 + 9 * b * c * d - 27 * a * d**2 - 27 * b**2 * e0 - 2 * c**3
    return invariant_i.reduce([relation]), invariant_j.reduce([relation])


expected_j = {
    "FH": 1728,
    "FG": -16 * (t**2 - 14 * t * p + p**2)**3 / (p * t * (t + p)**4),
    "HG": 16 * (t**2 + 14 * t * p + p**2)**3 / (p * t * (t - p)**4),
}
for name, quartic in (("FH", F * H), ("FG", F * G), ("HG", H * G)):
    invariant_i, invariant_j = quartic_invariants(quartic)
    discriminant = 4 * invariant_i**3 - invariant_j**2
    assert discriminant != 0
    actual_j = (1728 * 4 * invariant_i**3) / discriminant
    assert (actual_j - expected_j[name]).numerator().reduce([relation]) == 0
print("Pairwise elliptic quotient invariants verified.")

field = parameters.quotient(relation).fraction_field()
tq, eq, pq = map(field, parameters.quotient(relation).gens())
normalized = PolynomialRing(field, "s")
s = normalized.gen()
r = (tq - pq) / (tq + pq)
k = 8 * tq * pq / (tq - pq)
z_left, z_right = -eq * r, -eq / r

for poly, expected in (
    (F, k * (s**2 - r)),
    (H, pq * k * (s**2 + r)),
    (G, 2 * tq * pq * k * (s**2 + (pq / tq) * r)),
):
    a, b, c = map(field, [poly[2], poly[1], poly[0]])
    z_num = z_left - z_right * s
    assert a * z_num**2 + b * z_num * (1 - s) + c * (1 - s)**2 == expected

z = normalized.gen()
U, V = z - z_left, z - z_right
f = (z - eq)**2 - 4 * tq
h = tq * (z + eq)**2 + 4 * pq**2
x_real_sq = -f * h / (16 * tq)
x_imag = (eq**2 - z**2) / 4
assert pq**2 - x_real_sq - x_imag**2 == -eq**2 * U * V / 4
r0 = pq * r * V**2 / U**2
assert (r0.numerator()**2 - pq**2 * r0.denominator()**2) * eq**2 * U**2 * V**2 == (
    64 * pq**2 * x_real_sq * r0.numerator() * r0.denominator()
)

sample = run_path(str(Path(__file__).with_name("check-fixed-d-descent.py")))
p, t, e, z = (sample[name] for name in ("p", "t", "e", "z"))
r = (t - p) / (t + p)
S = (z + e * r) / ((z + e / r) * r.sqrt())
lam = p / t
delta = 1 if (t - p).is_square() else p
assert delta == 1
assert ((1 - S**2) / (p * delta)).is_square()
assert ((1 + S**2) / delta).is_square()
assert not sample["case"]["local_square"]((S**2 + lam) / (2 * delta), 13)

E = EllipticCurve(QQ, [0, 0, 0, -p**2, 0])
E_plus = EllipticCurve(QQ, [0, 0, 0, 4 * p**2, 0])
assert E.isogeny(E(0, 0)).codomain().is_isomorphic(E_plus)
rational_x = p / S**2
R = E(rational_x, (rational_x * (rational_x**2 - p**2)).sqrt())
assert all((coordinate / squareclass).is_square()
           for coordinate, squareclass in zip(
               (R[0], R[0] - p, R[0] + p), (p, delta, p * delta)
           ))
assert (S**2 + lam) / (t + R[0]) == (S / t.sqrt())**2
assert not sample["case"]["local_square"]((t + R[0]) / (2 * delta), 13)

Q = sample["Q"]
D = E(sample["D"])
R_minus = E(sample["cm"](Q - sample["conjugate"](Q)))
assert R[0] == (R_minus + D + E(p, 0))[0]
assert t + R[0] == sample["G"] * (t + p) * R[0] * (1 - S * r.sqrt())**2 / (2 * p**3)
print("Normalized equations, midpoint identity and norm factor verified at p=1249.")

n = 161
E = EllipticCurve(QQ, [0, 0, 0, -n**2, 0])
i = sample["i"]
E_K = E.change_ring(i.parent())
R_minus = E(289, 4080)
T_plus = E(n, 0)
D = R_minus + T_plus
R = R_minus + D + T_plus
W = E_K(i * 23**2, (1 - i) * 23**2 * 17)
conjugate_W = E_K(*(coordinate.conjugate() for coordinate in W.xy()))
if W + conjugate_W != E_K(R_minus):
    W = -W
assert W == E_K(R_minus) - E_K(-W[0], i * W[1])
Q = W + E_K(D)
M = E_K(D) + E_K(-D[0], i * D[1])
z = QQ(2 * (Q[1] + M[1]) / ((Q[0] - M[0]) * (1 - i)))
t, e = D[0], D[1] / D[0]
r = (t - n) / (t + n)
s = (z + e * r) / (z + e / r)
assert not r.is_square()
assert R[0] == n * r / s**2
norm_value = (Q[0] - n * i).norm() / 2
assert norm_value == 2 * n**3 * (t + R[0]) / ((t + n) * R[0] * (1 - s)**2)
assert (norm_value * (t + R[0]) / (2 * (t - n))).is_square()
kappa = (i * n, (i - 1) * 23, (1 + i) * 7)
assert all((value / squareclass).is_square()
           for value, squareclass in zip((Q[0], Q[0] - n, Q[0] + n), kappa))
print("Composite example n=161 verified, including the corner Kummer class.")
