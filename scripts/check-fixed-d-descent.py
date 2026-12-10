# Run with `sage -python check-fixed-d-descent.py`.
from pathlib import Path
from runpy import run_path

from sage.all import PolynomialRing, QQ


parameters = PolynomialRing(QQ, names=("t", "e", "p"))
t, e, p = parameters.gens()
polynomials = PolynomialRing(parameters, "z")
z = polynomials.gen()
relation = t * e**2 - t**2 + p**2

first = (z - e)**2 - 4 * t
second = t * (z + e)**2 + 4 * p**2
third = (
    t * (2 * p + e**2) * z**2
    + 2 * e * (t**2 + p**2) * z
    + t * (e**4 - 2 * p * e**2 + 8 * p**2)
)
assert (first.resultant(second) - 64 * p**2 * t**2).reduce([relation]) == 0
assert (first.resultant(third) - 64 * p**2 * t**2 * (t + p)**2).reduce(
    [relation]
) == 0
assert (second.resultant(third) - 64 * p**4 * t**2 * (t - p)**2).reduce(
    [relation]
) == 0
assert (third.discriminant() + 64 * p**3 * t**2).reduce([relation]) == 0
print("Symbolic discriminant and three resultants verified.")

case = run_path(str(Path(__file__).with_name("check-prime-kernel.py")))
E, p, i, Q, cm = (case[name] for name in ("E", "p", "i", "Q", "cm"))


def conjugate(point):
    return E(point[0].conjugate(), point[1].conjugate())


difference = Q + conjugate(Q) - cm(Q - conjugate(Q))
rational_curve = E.change_ring(QQ)
halves = (E(half) for half in rational_curve(difference).division_points(2))
D, = [half for half in halves
      if QQ(half[0]) > p and conjugate(Q - half) == cm(Q - half)]
t = QQ(D[0])
e = QQ(D[1] / D[0])
assert t.is_square()
assert any(all((value / squareclass).is_square() for value in (t - p, t + p))
           for squareclass in (1, p))

M = D + cm(D)
A = -e**2 / 2
B = -e * (t**2 + p**2) / (4 * t)
assert M == E(i * A, (1 + i) * B)
z = QQ(2 * (Q[1] + M[1]) / ((Q[0] - M[0]) * (1 - i)))
F = (z - e)**2 - 4 * t
H = (z + e)**2 + 4 * p**2 / t
G = (p - A) * z**2 / 4 - B * z + (A**2 + A * p + 2 * p**2) / 2
assert e**2 - z**2 == 4 * QQ((Q[0] - Q[0].conjugate()) / (2 * i))
assert -F * H / 4 == QQ(Q[0] + Q[0].conjugate())**2
real_x = QQ((Q[0] + Q[0].conjugate()) / 2)
imag_x = QQ((Q[0] - Q[0].conjugate()) / (2 * i))
assert z + e == (2 * Q[1] / (1 + i) + e * (imag_x - i * real_x) - e * p**2 / t
                 ) / (imag_x + e**2 / 2 - i * real_x)
assert (z + e).valuation(2) == 1 - e.valuation(2)
assert F.valuation(2) == 3
assert (-F / 2).is_square() and (H / 2).is_square()
assert G == case["f"] and not case["local_square"](G, 13)
print("At p=1249, eta=2 and G is a nonsquare in Q_13.")
