# Run with `sage -python check-prime-kernel.py`.
from sage.all import (EllipticCurve, GF, QQ, ZZ, QuadraticField, inverse_mod,
                      is_prime, kronecker, power_mod, prime_range)

def split_prime_signs(q):
    field = GF(q)
    r = field(-1).sqrt()
    components = []
    for root in (r, -r):
        corners = (field(0), field(1), root, 1 + root)
        signs = set()
        for a in field:
            values = [kronecker(ZZ(a - corner), q) for corner in corners]
            for s in (1, -1):
                if all(value in (0, target)
                       for value, target in zip(values, (-s, s, s, s))):
                    signs.add(s)
        components.append(signs)
    return components[0] & components[1]


small_split_primes = [q for q in prime_range(160) if q % 4 == 1]
assert [q for q in small_split_primes if not split_prime_signs(q)] == [5]
print("Split primes below 160:", small_split_primes)

p = 1249
assert is_prime(p) and p % 16 == 1
assert kronecker(p, 5) == 1 and power_mod(2, (p - 1) // 4, p) == 1

K = QuadraticField(-1, "i")
i = K.gen()
E = EllipticCurve(K, [0, 0, 0, -p**2, 0])
P = E(QQ("6497887039943159329/2523567281414400"),
      QQ("14484568564308881477258907983/126771705209926153728000"))
R = E(QQ("450840289/101761"), QQ("9184412287440/32461759"))


def cm(Q):
    if Q.is_zero():
        return Q
    return E(-Q[0], i * Q[1])


def local_square(a, q):
    if a == 0:
        return True
    v = a.valuation(q)
    if v % 2 != 0:
        return False
    unit = a / QQ(q)**v
    if q == 2:
        return (unit.numerator() * inverse_mod(unit.denominator(), 8)) % 8 == 1
    return kronecker(unit.numerator() * unit.denominator(), q) == 1


def fixed_corner_class(Q):
    if Q.is_zero() or Q[1] == 0:
        return False
    x = Q[0]
    return all(a.is_square() for a in (x / i, (x - p) / ((i - 1) * p),
                                       (x + p) / ((1 + i) * p)))


def norm_value(Q):
    return QQ((Q[0] - p * i).norm() / 2)


# Check this point without a rank or saturation assumption on P and R.
J = E((-9051170324389371360 + 3345951505456573729 * i) / 7726038890656321,
      (22676743632981391736774020847 + 10435953304542756451853285713 * i)
      / 679102508820592440406369)
H = E((-346320 + 101761 * i) / 289, (-142937839 - 78014321 * i) / 4913)
assert 2 * J == P + cm(P) + E(0, 0)
assert 2 * H == R + cm(R)

Q = 3 * cm(J) - 2 * H + 4 * cm(H) + E(p, 0)
assert fixed_corner_class(Q)
places = (2, 3, 5, 7, p)
f = norm_value(Q)
assert f > 0 and not f.is_square()
assert all(local_square(f, q) for q in places)
assert [f.valuation(q) for q in places] == [10, 4, 2, 0, 2]

delta = Q[0] - p * i
assert delta.valuation(K.ideal(3)) > 0
assert any(delta.valuation(K.ideal(prime)) > 0 for prime in (2 - i, 2 + i))
four_Q = 4 * Q
assert four_Q.is_zero() or four_Q[0].valuation(K.ideal(7)) < 0
print("Q = 3*[i]J - 2*H + 4*[i]H + (p, 0)")
print("q, v_q(f), f locally square:",
      [(q, f.valuation(q), local_square(f, q)) for q in places])
print("The norm value f is not a rational square.")
