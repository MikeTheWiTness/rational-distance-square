# Run with `sage -python check-trace-descent.py`.
from pathlib import Path
from runpy import run_path

from sage.all import GF, QQ

case = run_path(str(Path(__file__).with_name("check-prime-kernel.py")))
E, p, i, cm = (case[name] for name in ("E", "p", "i", "cm"))
fixed_corner_class = case["fixed_corner_class"]
Q = case["Q"]


def traces(point):
    conjugate = E(point[0].conjugate(), point[1].conjugate())
    return point + conjugate, cm(point - conjugate)


plus, minus = traces(Q)
torsion = (E(0), E(0, 0), E(p, 0), E(-p, 0))
u = QQ(minus[0]).sqrt()
v = QQ((minus[0] - p) / 2).sqrt()
w = QQ((minus[0] + p) / 2).sqrt()
scale = (v + w)**2
diagonal = E(i * scale, (1 - i) * scale * u)
if traces(diagonal) != (minus, minus):
    diagonal = -diagonal
if not fixed_corner_class(diagonal):
    diagonal += E(0, 0)
assert fixed_corner_class(diagonal) and traces(diagonal) == (minus, minus)

rational_curve = E.change_ring(QQ)
half = rational_curve(plus - minus).division_points(2)[0]
theta = (half[0].valuation(p) + (half[0] - p).valuation(2)) % 2
assert theta == 0
lifts = [diagonal + E(half) + point for point in torsion]
assert [point for point in lifts if fixed_corner_class(point)] == [Q]
print("The trace pair reconstructs Q uniquely with theta((R+ - R-)/2) = 0.")

q = 13
shifted = [point - E(p, 0) for point in (plus, minus)]
parameters = [QQ(-point[0] / point[1]) for point in shifted]
assert [parameter.valuation(q) for parameter in parameters] == [1, 1]
# At an odd good prime the formal logarithm is t modulo q^2 on E_1.
residues = [GF(q)(parameter / q) for parameter in parameters]
assert residues == [2, 12]
local_unit = sum(residue**2 for residue in residues)
assert local_unit == 5 and not local_unit.is_square()
assert not case["local_square"](case["f"], q)
print("Modulo 13 the two log quotients are 2 and 12; their square sum is 5.")

q = 3
assert QQ((plus - minus)[0]).valuation(q) == -case["f"].valuation(q) == -4
print("At 3 the valuation of x(R+ - R-) is -4.")
