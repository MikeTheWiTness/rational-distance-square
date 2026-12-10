# Run with SageMath: sage -python rank-two-trace-sieve.py [p ...]
from argparse import ArgumentParser
from functools import lru_cache
from itertools import product
from math import isqrt

from sage.all import (EllipticCurve, GF, QQ, ZZ, QuadraticField, gcd, is_prime,
                      kronecker, lcm, pari, power_mod, prime_range)


K = QuadraticField(-1, "i")
i = K.gen()


def admissible_prime(p):
    return p % 16 == 1 and kronecker(p, 5) == 1 and power_mod(2, (p - 1) // 4, p) == 1


def tunnell_obstruction(n):
    def count(coefficient):
        total = 0
        for z in range(isqrt(n // coefficient) + 1):
            remaining = n - coefficient * z*z
            for x in range(isqrt(remaining // 2) + 1):
                y_squared = remaining - 2*x*x
                if isqrt(y_squared)**2 == y_squared:
                    total += (1 if z == 0 else 2) * (1 if x == 0 else 2) * (1 if y_squared == 0 else 2)
        return total

    return count(8) != 2 * count(32)


def in_trace_coset(point, p):
    if point.is_zero() or point[1] == 0 or QQ(point[0]) <= p:
        return False
    x = QQ(point[0])
    return all(a.is_square() for a in (x, (x - p) / 2, (x + p) / 2))


def denominator_primes(points, modulus):
    # At a good prime, a point reduces to O exactly when its x has a pole.
    common = gcd([(modulus * point)[0].denominator() for point in points])
    return [q for q, _ in common.sqrt().factor(proof=True)]


def isogenous_points(curve, p, known, effort):
    pari_curve = pari(curve)
    for root in (0, p, -p):
        a = -6 * root
        b = 4 * p**2 - 3 * root**2
        source = EllipticCurve(QQ, [0, a, 0, b, 0])
        if effort > 4:
            pari.setrand(p)
        source_points = pari(source).ellrank(effort)[3]
        mapped = []
        for x_raw, y_raw in source_points:
            x, y = QQ(x_raw), QQ(y_raw)
            # Apply the dual 2-isogeny and translate back to the model of E_p.
            point = curve(root + (x + a + b/x)/4, y * (1 - b/x**2)/8)
            mapped.append(list(point.xy()))
        if mapped:
            known = pari_curve.ellrank(0, pari(list(known) + mapped))[3]
        if len(known) >= 2:
            break
    return known


def exclude_prime(p, isogeny_effort=4):
    assert is_prime(p) and admissible_prime(p)
    if tunnell_obstruction(p):
        return "Tunnell rank zero"
    rational_curve = EllipticCurve(QQ, [0, 0, 0, -p * p, 0])
    pari.setrand(p)
    lower, upper, _, known = pari(rational_curve).ellrank(5)
    if upper <= 1:
        return f"rank at most {upper}"
    if upper != 2:
        return f"unresolved: rank bounds {(lower, upper)}"
    if p == 1249:
        known = [
            ["6497887039943159329/2523567281414400",
             "14484568564308881477258907983/126771705209926153728000"],
            ["450840289/101761", "9184412287440/32461759"],
        ]
    if len(known) < 2 and (lower == 2 or isogeny_effort > 4):
        known = isogenous_points(rational_curve, p, known, isogeny_effort)
    if lower != 2 and len(known) < 2:
        return f"unresolved: rank bounds {(lower, upper)}"
    points = [rational_curve(QQ(x), QQ(y)) for x, y in known]
    rational_torsion = rational_curve.torsion_points()
    for point in points:
        four = 4 * point
        if (not four.is_zero() and QQ(-four[0] / four[1]).valuation(2) == 5
                and any(in_trace_coset(point + T, p) for T in rational_torsion)):
            return "2-adic obstruction from one trace point"
    if len(points) < 2:
        return "unresolved: insufficient explicit points"
    basis, index, _ = rational_curve.saturation(points)
    if len(basis) != 2:
        return "unresolved: insufficient independent generators"
    E = rational_curve.change_ring(K)
    P, R = map(E, basis)
    torsion = (E(0), E(0, 0), E(p, 0), E(-p, 0))

    def cm(point):
        return point if point.is_zero() else point.curve()(-point[0], i * point[1])

    def fixed_class(point):
        if point.is_zero() or point[1] == 0:
            return False
        x = point[0]
        return all(a.is_square() for a in (x / i, (x - p) / ((i - 1) * p),
                                           (x + p) / ((1 + i) * p)))

    parities = tuple(product((0, 1), repeat=2))
    small_points = {(a, b): a * P + b * R for a, b in parities}
    trace_base = next((point + T for point in small_points.values() for T in torsion
                       if in_trace_coset(point + T, p)), None)
    if trace_base is None:
        return "empty rational trace coset"
    x0 = QQ(trace_base[0])
    u, v, w = [a.sqrt() for a in (x0, (x0 - p) / 2, (x0 + p) / 2)]
    h = (v + w)**2
    base = E(i * h, (1 - i) * h * u)
    conjugate = E(base[0].conjugate(), base[1].conjugate())
    if base + conjugate != trace_base:
        base = -base
    if not fixed_class(base):
        base += torsion[1]
    assert fixed_class(base)
    shifts = {}
    for left, right in product(parities, repeat=2):
        if p % 3 == 2 and left == right:
            continue
        point = base + small_points[left] - cm(small_points[right])
        matches = [j for j, T in enumerate(torsion) if fixed_class(point + T)]
        assert len(matches) <= 1
        if matches:
            shifts[left + right] = matches[0]

    def log_approx(point, q, precision):
        four = 4 * point
        assert not four.is_zero()
        t = QQ(-four[0] / four[1])
        n = t.valuation(q)
        assert n >= 1
        # All non-linear log terms have degree k >= 5 with k = 1 mod 4.
        terms = range(5, 2 * precision + 9, 4)
        assert all(k * n - ZZ(k).valuation(q) - ZZ(4).valuation(q) >= precision
                   for k in terms)
        return (t / 4) % (q**precision)

    two_logs = tuple(log_approx(point, 2, 11) for point in (trace_base, P, R))
    two_valuations = [value.valuation(2) for value in two_logs]
    if two_valuations[0] <= min(two_valuations[1:]) and two_logs[0] != 0:
        return "2-adic obstruction from saturated basis"
    three_logs = tuple(log_approx(point, 3, 5) for point in (trace_base, P, R))
    def filter_at_prime(q):
        if q == p:
            return None
        F = GF(q)
        rational_reduction = rational_curve.change_ring(F)

        def reduce_rational(point):
            if point.is_zero() or QQ(point[0]).valuation(q) < 0:
                return rational_reduction(0)
            return rational_reduction(F(QQ(point[0])), F(QQ(point[1])))

        exponent = lcm([2] + [reduce_rational(point).order() for point in (P, R)])
        if 720 % exponent:
            return None
        primes = K.ideal(q).prime_factors()
        components = []
        for prime in primes:
            residue = prime.residue_field() if len(primes) == 1 else F
            reduce_int = prime.residue_field()
            image_i = residue(reduce_int(i))
            curve = E.change_ring(residue)

            def reduce_point(point):
                if point.is_zero() or point[0].valuation(prime) < 0:
                    return curve(0)
                return curve(residue(reduce_int(point[0])),
                             residue(reduce_int(point[1])))

            small_p, small_r = map(reduce_point, (P, R))
            points = [a * small_p for a in range(exponent)]
            other = [b * small_r for b in range(exponent)]
            left = [[A + B for B in other] for A in points]
            right = [[curve(0) if G.is_zero() else curve(-G[0], -image_i * G[1])
                      for G in row] for row in left]
            constants = [reduce_point(base + T) for T in torsion]
            components.append((curve, image_i, left, right, constants))
        return exponent, make_filter(p, q, exponent, components, shifts)

    candidates = tuple(shifts)
    modulus = 2
    seen = set()
    pending = set(prime_range(3, 1000))
    filters = {}
    print(p, "rank 2, saturated, initial index", index, flush=True)
    for target in (4, 12, 24, 120, 240, 720):
        # At the last stage, add primes of image exponent dividing 360.
        # Factoring at 720 directly can be much more expensive.
        denominator_modulus = 360 if target == 720 else target
        pending.update(q for q in denominator_primes(basis, denominator_modulus)
                       if q not in (2, p) and q not in filters)
        for q in sorted(pending):
            filters[q] = filter_at_prime(q)
        pending.clear()
        lift_offsets = tuple(product(range(0, target, modulus), repeat=4))
        modulus_step = target // modulus
        available = [(q, filters[q][1]) for q in sorted(filters)
                     if q not in seen and filters[q] is not None and target % filters[q][0] == 0]
        seen.update(q for q, _ in available)
        survivors = []
        for old in candidates:
            for step in lift_offsets:
                current = tuple(u + v for u, v in zip(old, step))
                if not log_screen(current, target, two_logs, 2, 11, 2):
                    continue
                if target % 3 == 0 and not log_screen(current, target, three_logs, 3, 5, 1):
                    continue
                if all(f(current) for _, f in available):
                    survivors.append(current)
        print(p, "modulus", target, "lifts", len(candidates) * modulus_step**4,
              "survivors", len(survivors), "new primes", [q for q, _ in available], flush=True)
        if not survivors:
            return f"sieve modulo {target}"
        candidates, modulus = survivors, target
    return f"unresolved: {len(candidates)} classes modulo {modulus}"


def trace_sieve(p):
    outcome = exclude_prime(p)
    print(p, outcome, flush=True)
    return not outcome.startswith("unresolved")


def log_screen(coeffs, modulus, values, q, precision, distance):
    base, first, second = values
    n = min(ZZ(first).valuation(q), ZZ(second).valuation(q))
    if n == float("inf"):
        return True
    limit = min(precision, n + ZZ(modulus).valuation(q) + ZZ(2).valuation(q))
    a, b, c, d = coeffs
    x = (base + 2 * (a * first + b * second)) % (q**limit)
    y = (base + 2 * (c * first + d * second)) % (q**limit)
    return x == 0 or y == 0 or abs(ZZ(x).valuation(q) - ZZ(y).valuation(q)) >= distance


def make_filter(p, q, exponent, components, shifts):
    forbid_infinity_delta_one = q % 8 == 3 and kronecker(p, q) == -1

    def corner_data(point, root):
        if point.is_zero():
            z = 1 + root
        elif point[0] == p * root:
            return None
        else:
            x = point[0]
            z = (1 + root) * x / (x - p * root)
        return z, (z, z - 1, z - root, z - 1 - root)

    @lru_cache(maxsize=131072)
    def test(residues):
        a, b, c, d = residues
        torsion = shifts[tuple(t % 2 for t in residues)]
        result = []
        at_infinity = False
        for _, root, left, right, constants in components:
            point = constants[torsion] + left[a][b] + right[c][d]
            if q == 7 and not (4 * point).is_zero():
                return False
            if q == 11 and (6 * point).is_zero():
                return False
            datum = corner_data(point, root)
            if datum is None:
                at_infinity = True
            else:
                result.append(datum[1])
        force_infinity = q in (3, 5) or q == 13 and kronecker(p, q) == 1
        if at_infinity and forbid_infinity_delta_one and (a - c) % 2 == (b - d) % 2 == 0:
            return False
        if at_infinity or force_infinity:
            return at_infinity
        if len(result) == 1:
            return all((z**(q + 1)).is_square() for z in result[0])
        return all((x * y).is_square() for x, y in zip(*result))

    return lambda coeffs: test(tuple(n % exponent for n in coeffs))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("primes", nargs="*", type=int)
    parser.add_argument("--range", type=int, nargs=2, metavar=("FIRST", "LAST"))
    parser.add_argument("--isogeny-effort", type=int, default=4)
    args = parser.parse_args()
    if args.range and args.primes:
        parser.error("choose either a range or a list of primes")
    if args.range:
        first, last = args.range
        primes = [p for p in prime_range(first, last + 1) if admissible_prime(p)]
    else:
        primes = args.primes or [1249, 25409, 25601, 34721, 35089, 37201, 40961, 43441]
    outcomes = {}
    for p in primes:
        outcome = exclude_prime(p, args.isogeny_effort)
        outcomes.setdefault(outcome, []).append(p)
        print(p, outcome, flush=True)
    for outcome, cases in outcomes.items():
        print(f"{outcome} ({len(cases)}):", cases)
