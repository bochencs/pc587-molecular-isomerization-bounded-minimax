"""Exact finite checks supporting the molecular compactness proof.

Run with python3 -I -B verify_pc587.py. Only the standard library is used.
Checks include symbolic kernel identities, the projected operator expansion,
the finite rank cases, barrier coefficients, heat iteration and contact graphs.
Analytic estimates and the topological argument require the written proof.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product


def require(condition, *details):
    if not condition:
        raise AssertionError(details)


def add(*terms):
    result = defaultdict(int)
    for coefficient, polynomial in terms:
        for key, value in polynomial.items():
            result[key] += coefficient * value
    return {k: v for k, v in result.items() if v}


def bump(index, axis, amount=1):
    return tuple(n + (amount if k == axis else 0) for k, n in enumerate(index))


def mul_x(poly, axis):
    return {bump(m, axis): c for m, c in poly.items()}


def derivative(poly, axis):
    return {bump(m, axis, -1): m[axis] * c for m, c in poly.items() if m[axis]}


def rotation(poly, i, j):
    return add((1, mul_x(derivative(poly, j), i)),
               (-1, mul_x(derivative(poly, i), j)))


def angular_laplacian(poly):
    return add(*[(1, rotation(rotation(poly, i, j), i, j))
                 for i, j in combinations(range(3), 2)])


def mul_poly(a, b):
    result = defaultdict(int)
    for m, c in a.items():
        for n, d in b.items():
            result[tuple(x + y for x, y in zip(m, n))] += c * d
    return {k: v for k, v in result.items() if v}


def kernel_checks():
    # The degree-j numerator P of a derivative of 1/r has denominator r^(2j+1).
    # Differentiating once gives r^2 d_i P - (2j+1) x_i P.
    zero = (0, 0, 0)
    kernels = {zero: {zero: 1}}
    for j in range(6):
        current = [(a, p) for a, p in kernels.items() if sum(a) == j]
        for a, p in current:
            for i in range(3):
                dp = derivative(p, i)
                q = add(*[(1, mul_x(mul_x(dp, k), k)) for k in range(3)],
                        (-(2*j+1), mul_x(p, i)))
                key = bump(a, i)
                require(kernels.setdefault(key, q) == q, "mixed derivatives", key)

    for a, p in kernels.items():
        j = sum(a)
        require(p and all(sum(m) == j for m in p), "homogeneity", a)
        trace = add(*[(1, derivative(derivative(p, k), k)) for k in range(3)])
        require(not trace, "harmonic numerator", a)
        require(not add((1, angular_laplacian(p)), (j*(j+1), p)),
                "rotation eigenvalue", a)
        if j <= 4:
            require(not add(*[(1, kernels[bump(a, k, 2)]) for k in range(3)]),
                    "tensor trace", a)
    require(len(kernels) == 84, "all multi-indices through degree six")

    # Part IV, section 6. At aligned frames the trace-free projection drops
    # out of the fourth derivative. Test the antisymmetric vector everywhere
    # and the three Kronecker contractions at the north pole.
    def fourth(i, k, j, l):
        indices = (i, j, k, l)
        return kernels[tuple(indices.count(axis) for axis in range(3))]

    for i, k in product(range(2), repeat=2):
        require(fourth(i, k, 0, 1) == fourth(i, k, 1, 0), "aligned kernel")
        for j, l in product(range(2), repeat=2):
            value = fourth(i, k, j, l).get((0, 0, 4), 0)
            terms = ((i == j and k == l), (i == k and j == l), (i == l and j == k))
            require(value == 3*sum(terms), "aligned quadrupole form")

    # Polarization checks the product identity for arbitrary linear combinations.
    # A degree-two direction contributes -12 to the norm-square Laplacian.
    # Each of the two dipole rotations contributes -4.
    for j in (1, 2):
        basis = [p for a, p in kernels.items() if sum(a) == j]
        for p, q in product(basis, repeat=2):
            pq = mul_poly(p, q)
            gradients = [(2, mul_poly(rotation(p, i, k), rotation(q, i, k)))
                         for i, k in combinations(range(3), 2)]
            require(angular_laplacian(pq) == add((-2*j*(j+1), pq), *gradients),
                    "dispersion product rule", j)
    return len(kernels)


def reduce_word(word):
    # P ground projection, S reduced inverse, K isolated Hamiltonian minus e.
    # Keep all other letters noncommuting. Return an integer sum of words.
    for i in range(len(word)-1):
        pair = word[i:i+2]
        left, right = word[:i], word[i+2:]
        if pair in ("PK", "KP", "PS", "SP"):
            return {}
        if pair == "PP":
            return reduce_word(left + "P" + right)
        if pair in ("KS", "SK"):
            return add((1, reduce_word(left + right)),
                       (-1, reduce_word(left + "P" + right)))
    return {word: 1}


def multiply_operators(*factors):
    result = {0: {"": 1}}
    for factor in factors:
        next_result = {}
        for i, words in result.items():
            for j, coefficient, suffix in factor:
                degree = i+j
                old = next_result.get(degree, {})
                new = add((1, old), *[(coefficient*c, reduce_word(w+suffix))
                                      for w, c in words.items()])
                next_result[degree] = new
        result = {d: p for d, p in next_result.items() if p}
    return result


def spectral_checks():
    trial = [(0, 1, "P"), (3, -1, "SFP")]
    adjoint = [(0, 1, "P"), (3, -1, "PFS")]
    operator = [(0, 1, "K"), (3, 1, "F"), (4, 1, "A"),
                (5, 1, "B"), (6, 1, "C")]
    gram = multiply_operators(adjoint, trial)
    require(gram == {0: {"P": 1}, 6: {"PFSSFP": 1}}, "Gram", gram)
    residual = multiply_operators(operator, trial)
    require({d: p for d, p in residual.items() if d < 4} == {3: {"PFP": 1}},
            "leading residual", residual)
    projected = multiply_operators(adjoint, operator, trial)
    require({d: p for d, p in projected.items() if d < 7} ==
            {3: {"PFP": 1}, 4: {"PAP": 1}, 5: {"PBP": 1},
             6: {"PCP": 1, "PFSFP": -1}}, "projected matrix", projected)
    # Completing the square in the complement costs the square of order four.
    require(2*4 >= 7 and 3+6 >= 7, "residual and normalization orders")


def lowest_rank(i, j):
    return i if i == j else min(i, j)+1


def weighted_checks():
    count = 0
    for m, n in product(range(1, 4), repeat=2):
        if m+n > 4:
            continue
        grades = list(product(range(1, m+1), range(1, n+1)))
        for (i, j), (u, v) in product(grades, repeat=2):
            s, h = Q(i+j, 2), Q(u+v, 2)
            require(5-s-h >= 1 and 6-s-h >= 2, "weighted errors")
            require(2*(2*s*s+s) <= (m+n)*(m+n+1), "minimum eigenvalue bound")
            for a, b in product(range(1, 5), repeat=2):
                if a+b > 5 or a < lowest_rank(i, u) or b < lowest_rank(j, v):
                    continue
                count += 1
                exponent = a+b-s-h
                require(exponent >= 0, "negative exponent", m, n, i, j, u, v, a, b)
                require((exponent == 0) == (2*a == i+u and 2*b == j+v),
                        "weighted blocks", i, j, u, v, a, b)
                if exponent == 0:
                    require((a+b)*(a+b+1) == (s*s+s)+(h*h+h)+2*s*h,
                            "matrix Laplacian")
                    if s == h:
                        require((i, j) == (u, v), "equal-weight blocks")
                if m == n == 2:
                    factor = 6*(a+b+1)-18-a*(a+1)-b*(b+1)
                    require(factor == (a-2)*(3-a)+(b-2)*(3-b), "heat multiplier")
                    if factor:
                        require((i, j) != (2, 2) and (u, v) != (2, 2),
                                "top block must vanish")
                        require({(i, j), (u, v)} != {(1, 2), (2, 1)},
                                "mixed grades cannot couple")
                        if exponent:
                            minimum = Q(1, 2) if (i, j) != (u, v) else 1
                            require(exponent >= minimum, "scaled block error")
                        if exponent == 0:
                            require((i, j) == (u, v) == (a, b), "parabolic limit")
                            require(factor == (-4 if (a, b) == (1, 1) else -2))
    require(6*6-18-8 == 10 and 6*7-18 == 24, "dispersion and error factors")
    require(count > 0)
    return count


def barrier_checks():
    # b_T / kappa has terms c r^i T^(-6-i). Check the radial Laplacian,
    # C^1 pasting at T and 30 T^6 b_T / kappa >= 0 for z = T/r >= 1.
    coeffs = {-6: Q(1, 30), -1: -Q(1, 5), 0: Q(1, 6)}
    laplace = {i-2: i*(i+1)*c for i, c in coeffs.items() if i*(i+1)}
    require(laplace == {-8: 1}, "radial Laplacian", laplace)
    require(sum(coeffs.values()) == 0 and sum(i*c for i, c in coeffs.items()) == 0,
            "barrier seam")
    z_polynomial = {(-i,): 30*c for i, c in coeffs.items()}
    square = {(2,): 1, (1,): -2, (0,): 1}
    positive = {(i,): 5-i for i in range(5)}
    require(z_polynomial == mul_poly(square, positive), "barrier sign")
    require(2**6 < 128 and Q(1, 2)*128 > 1, "dyadic growth constants")


def heat_iteration_checks():
    # Part V, sections 3-4. The area calculation uses volume divided by pi.
    fraction = (1-Q(1, 2))/(128-Q(1, 2))
    radial_volume = (Q(3, 2)**3-Q(1, 2)**3)/3
    require(fraction == Q(1, 255) and radial_volume == Q(13, 12))
    require(fraction * Q(4, 3) * Q(1, 2)**3 / radial_volume == Q(2, 3315))
    require(3*6-18 == 0 and (6*6-18)-8 == 10, "time change")

    # A rotation chart has quadratic numerator and denominator. Both
    # frame ranks are at most two. Each principal d-minor uses d entries.
    # Store exponents multiplied by d so these equalities hold for any d.
    degree_per_row = 2*(2+2)
    d_beta = Q(1, 2)/degree_per_row
    d_step = d_beta/6
    d_gain = d_beta - Q(6, 2)*d_step
    require(d_beta == Q(1, 16) and d_gain == d_beta/2, "heat gain")
    m_per_rank, q_per_rank = 128, 384
    require(3 + m_per_rank*d_gain == 7, "iterated terminal term")
    require(3 + q_per_rank*d_step == 7, "lateral error")
    require(1/(1-Q(1, 2)) == 2, "geometric majorant")


def opposite(signs):
    return {frozenset((i, j)) for i, j in combinations(range(len(signs)), 2)
            if signs[i]*signs[j] < 0}


def contact_checks():
    # Exhaust finite sign patterns, without sampling nuclear coordinates.
    # The written combinatorial argument treats every number of fragments.
    pattern_count = 0
    comparisons = 0
    for k in range(2, 7):
        patterns = []
        for signs in product((-1, 0, 1), repeat=k):
            if 1 not in signs or -1 not in signs:
                continue
            edges = opposite(signs)
            pattern_count += 1
            patterns.append((signs, edges))
            for hub, sign in enumerate(signs):
                if not sign or (signs.count(-sign) == 1 and signs.count(sign) > 1):
                    continue
                incident = [edge for edge in edges if hub in edge]
                require(incident, "isolated charged hub", signs, hub)
                for edge in edges:
                    require(hub in edge or any(not edge & f for f in incident),
                            "missing adjacent or disjoint bridge", signs, hub, edge)
        for (a, ea), (b, eb) in combinations(patterns, 2):
            comparisons += 1
            if ea & eb:
                continue
            witness = any(b[i]*b[j] == 0 for i, j in ea)
            reverse = any(a[i]*a[j] == 0 for i, j in eb)
            require(witness or reverse, "no cross-allocation bridge", a, b)
    for labels in product(range(3), repeat=3):
        if all(labels.count(x) >= 2 for x in labels):
            require(len(set(labels)) == 1, "neutral triangle")
    # In the tied triple the separation scales are d and d^2/K.
    # The neutral remainder d*S^(-4) must be smaller than d^(-6).
    require(1-4*2 < -6 and 1 < Q(3, 2) < 2, "triple scales")
    return pattern_count, comparisons


def main():
    kernels = kernel_checks()
    spectral_checks()
    blocks = weighted_checks()
    barrier_checks()
    heat_iteration_checks()
    patterns, pairs = contact_checks()
    print(f"PASS   {kernels} Coulomb derivative tensors and angular identities")
    print(f"PASS   Projected operator expansion and {blocks} weighted block cases")
    print("PASS   Barrier, heat multiplier, dispersion and frame iteration exponents")
    print(f"PASS   {patterns} sign patterns and {pairs} allocation comparisons")
    print("Finite exact checks only. The analytic proof is in PROOF.md.")


if __name__ == "__main__":
    main()
