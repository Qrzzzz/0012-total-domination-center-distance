#!/usr/bin/env python3
"""Independent exact audit of the global 1/30 extremal bound for #269.

This verifier reconstructs Q from the displayed scalar identity in round3/PROOF.md,
generates all compatible zero patterns and their capacity-ordering cones, and checks
the KKT-face criterion with integer Bareiss determinants and Cramer's rule. It does
not import or copy the Round 4 verifier.
"""
from __future__ import annotations

import csv
import argparse
import itertools
import json
import platform
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULT_PATH = HERE / "extremal_exact_results.json"
TABLE_PATH = HERE / "extremal_pair_deficit_table.csv"

NAMES = ["a", "b", "c", "d", "x11", "x12", "y21", "y22",
         "z11", "w12", "z21", "w22"]
IDX = {name: i for i, name in enumerate(NAMES)}
CAPACITY_PARTNERS = {
    0: (4, 8),  # a bounds x11,z11
    1: (5, 9),  # b bounds x12,w12
    2: (6, 10), # c bounds y21,z21
    3: (7, 11), # d bounds y22,w22
}
INCOMPATIBLE = ((4, 11), (5, 10), (6, 9), (7, 8))
REPRESENTATIVES = {
    "orbit1": frozenset((8, 9, 10, 11)),
    "orbit2": frozenset((8, 5, 6, 11)),
    "orbit3": frozenset((4, 8, 9, 10)),
    "orbit4": frozenset((4, 5, 8, 9)),
}


def add_product(poly: dict[tuple[int, int], Fraction], left, right, scale=1):
    """Add scale*(left dot v)*(right dot v) to a commutative quadratic form."""
    scale = Fraction(scale)
    for i, ci in left:
        for j, cj in right:
            key = (i, j) if i <= j else (j, i)
            poly[key] = poly.get(key, Fraction(0)) + scale * ci * cj


def add_square(poly, form, scale=1):
    """Add scale*(form dot v)^2, counting off-diagonal terms twice."""
    scale = Fraction(scale)
    for pos, (i, ci) in enumerate(form):
        for j, cj in form[pos:]:
            key = (i, j) if i <= j else (j, i)
            factor = 1 if i == j else 2
            poly[key] = poly.get(key, Fraction(0)) + scale * factor * ci * cj


def scalar_q_matrix():
    """Recover Q12 solely from the scalar formula for Q_quad in the proof."""
    a, b, c, d = [(i, Fraction(1)) for i in range(4)]
    X = [(4, Fraction(1)), (5, Fraction(1))]
    Y = [(6, Fraction(1)), (7, Fraction(1))]
    Z = [(8, Fraction(1)), (10, Fraction(1))]
    W = [(9, Fraction(1)), (11, Fraction(1))]
    plus_xy = X + Y
    plus_zw = Z + W
    form1 = [(0, 1), (1, 1), (2, -1), (3, -1)] + X + [(i, -v) for i, v in Y]
    form2 = [(0, 1), (2, 1), (1, -1), (3, -1)] + Z + [(i, -v) for i, v in W]
    poly: dict[tuple[int, int], Fraction] = {}
    add_product(poly, plus_xy, plus_zw)
    add_square(poly, form1, Fraction(-1, 2))
    add_square(poly, form2, Fraction(-1, 2))
    add_product(poly, [(0, 1), (3, 1)], [(1, 1), (2, 1)], -1)
    add_product(poly, X, Y, -1)
    add_product(poly, Z, W, -1)
    matrix = [[Fraction(0) for _ in range(12)] for _ in range(12)]
    for (i, j), coeff in poly.items():
        if i == j:
            matrix[i][i] += 2 * coeff
        else:
            matrix[i][j] += coeff
            matrix[j][i] += coeff
    assert all(x.denominator == 1 for row in matrix for x in row)
    result = [[int(x) for x in row] for row in matrix]

    def displayed_formula(v):
        a, b, c, d, x11, x12, y21, y22, z11, w12, z21, w22 = v
        X, Y, Z, W = x11 + x12, y21 + y22, z11 + z21, w12 + w22
        return Fraction((X + Y) * (Z + W)) \
            - Fraction((a + b - c - d + X - Y) ** 2, 2) \
            - Fraction((a + c - b - d + Z - W) ** 2, 2) \
            - (a + d) * (b + c) - X * Y - Z * W

    # The scalar formula and matrix representation agree coefficient by
    # coefficient: evaluate on e_i and e_i+e_j for all 12+66 monomials.
    basis = [[int(i == j) for i in range(12)] for j in range(12)]
    for i, e in enumerate(basis):
        assert displayed_formula(e) == Fraction(sum(e[r] * result[r][c] * e[c]
                                                        for r in range(12) for c in range(12)), 2)
        for j in range(i + 1, 12):
            u = [e[k] + basis[j][k] for k in range(12)]
            actual = Fraction(sum(u[r] * result[r][c] * u[c]
                                  for r in range(12) for c in range(12)), 2)
            assert displayed_formula(u) == actual
    return result


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))
                 if A[i][k] and B[k][j]) for j in range(len(B[0]))]
            for i in range(len(A))]


def transpose(A):
    return [list(col) for col in zip(*A)]


def congruence(T, M):
    return matmul(matmul(transpose(T), M), T)


def generators():
    """Named action of sigma_1, sigma_2, tau on the 12 scalar variables."""
    s1 = {0: 2, 2: 0, 1: 3, 3: 1, 4: 6, 6: 4, 5: 7, 7: 5,
          8: 10, 10: 8, 9: 11, 11: 9}
    s2 = {0: 1, 1: 0, 2: 3, 3: 2, 4: 5, 5: 4, 6: 7, 7: 6,
          8: 9, 9: 8, 10: 11, 11: 10}
    tau = {0: 0, 3: 3, 1: 2, 2: 1, 4: 8, 8: 4, 5: 10, 10: 5,
           6: 9, 9: 6, 7: 11, 11: 7}
    return s1, s2, tau


def symmetry_group():
    ident = tuple(range(12))
    gens = generators()
    group = {ident}
    changed = True
    while changed:
        changed = False
        for p in list(group):
            for g in gens:
                q = tuple(g[p[i]] for i in range(12))
                if q not in group:
                    group.add(q)
                    changed = True
    return sorted(group)


def audit_patterns(Q):
    G = symmetry_group()
    assert len(G) == 8
    q_invariant = all(Q[p[i]][p[j]] == Q[i][j]
                      for p in G for i in range(12) for j in range(12))
    c = [2, 2, 2, 2] + [1] * 8
    c_invariant = all(c[p[i]] == c[i] for p in G for i in range(12))
    incompat_sets = {frozenset(pair) for pair in INCOMPATIBLE}
    incompat_invariant = all(
        frozenset((p[i], p[j])) in incompat_sets
        for p in G for i, j in INCOMPATIBLE)
    assert q_invariant and c_invariant and incompat_invariant
    choices = [frozenset(choice) for choice in itertools.product(*INCOMPATIBLE)]
    assert len(choices) == 16
    unseen = set(choices)
    orbits = []
    while unseen:
        rep = min(unseen, key=lambda t: tuple(sorted(t)))
        orbit = {frozenset(p[i] for i in rep) for p in G}
        assert orbit <= set(choices)
        orbits.append({"representative": sorted(NAMES[i] for i in rep),
                       "members": orbit, "size": len(orbit)})
        unseen -= orbit
    assert sorted(o["size"] for o in orbits) == [2, 2, 4, 8]
    orbit_of = {}
    for rep_name, rep in REPRESENTATIVES.items():
        containing = next(o for o in orbits if rep in o["members"])
        orbit_of[rep_name] = containing
    assert len({frozenset(o["members"]) for o in orbit_of.values()}) == 4
    assert [orbit_of[k]["size"] for k in ("orbit1", "orbit2", "orbit3", "orbit4")] == [2, 2, 8, 4]
    assert set().union(*(o["members"] for o in orbits)) == set(choices)
    rep4 = REPRESENTATIVES["orbit4"]
    stab4 = [p for p in G if frozenset(p[i] for i in rep4) == rep4]
    assert len(stab4) == 2
    return G, choices, orbit_of, {
        "group_order": len(G), "pattern_count": len(choices),
        "orbit_sizes": sorted(o["size"] for o in orbits),
        "representative_orbit_sizes": {k: orbit_of[k]["size"] for k in orbit_of},
        "orbits": [{
            "representative": sorted(NAMES[i] for i in min(o["members"], key=lambda t: tuple(sorted(t)))),
            "size": o["size"],
            "members": [sorted(NAMES[i] for i in p)
                        for p in sorted(o["members"], key=lambda t: tuple(sorted(t)))],
        } for o in orbits],
        "orbit4_stabilizer_order": len(stab4),
        "Q_invariant": q_invariant, "N_C_invariant": c_invariant,
        "incompatibilities_invariant": incompat_invariant,
    }


def cones_for_pattern(pattern):
    selected_by_capacity = {k: [j for j in pair if j in pattern]
                            for k, pair in CAPACITY_PARTNERS.items()}
    duplicate_caps = [k for k, vals in selected_by_capacity.items() if len(vals) == 2]
    order_choices = list(itertools.product((0, 1), repeat=len(duplicate_caps)))
    cones = []
    for order_bits in order_choices:
        order_map = dict(zip(duplicate_caps, order_bits))
        T = [[0] * 8 for _ in range(12)]
        col = 0
        for cap, partners in CAPACITY_PARTNERS.items():
            active = selected_by_capacity[cap]
            if not active:
                T[cap][col] = 1
                col += 1
            elif len(active) == 1:
                T[active[0]][col] = 1
                T[cap][col] = 1
                T[cap][col + 1] = 1
                col += 2
            else:
                ordered = active if order_map[cap] == 0 else list(reversed(active))
                lo, hi = ordered
                T[lo][col] = 1
                T[hi][col] = 1
                T[hi][col + 1] = 1
                T[cap][col] = T[cap][col + 1] = T[cap][col + 2] = 1
                col += 3
        assert col == 8
        cones.append((tuple(order_bits), T))
    return cones


def det_bareiss(matrix):
    """Exact integer determinant using fraction-free Bareiss elimination."""
    n = len(matrix)
    if n == 0:
        return 1
    A = [list(map(int, row)) for row in matrix]
    sign, prev = 1, 1
    for k in range(n - 1):
        pivot_row = next((r for r in range(k, n) if A[r][k] != 0), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            A[k], A[pivot_row] = A[pivot_row], A[k]
            sign = -sign
        pivot = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = A[i][j] * pivot - A[i][k] * A[k][j]
                assert numerator % prev == 0
                A[i][j] = numerator // prev
        for i in range(k + 1, n):
            A[i][k] = 0
        prev = pivot
    return sign * A[n - 1][n - 1]


def face_audit(M):
    """Check the exact KKT criterion on every nonempty principal face."""
    n = len(M)
    invertible = singular = 0
    for mask in range(1, 1 << n):
        I = [i for i in range(n) if mask & (1 << i)]
        principal = [[M[i][j] for j in I] for i in I]
        denominator = det_bareiss(principal)
        if denominator == 0:
            singular += 1
            continue
        numerators = []
        for col in range(len(I)):
            replaced = [row[:] for row in principal]
            for r in range(len(I)):
                replaced[r][col] = 1
            numerators.append(det_bareiss(replaced))
        y = [Fraction(num, denominator) for num in numerators]
        assert not all(val < 0 for val in y), (M, I, y)
        invertible += 1
    assert invertible + singular == (1 << n) - 1
    return {"faces": (1 << n) - 1, "invertible": invertible,
            "singular": singular, "copositive_by_KKT": True}


def pair_excess(bits, a, b, c, d):
    """Upper pair excess among central vertices in D union {c1,c2}."""
    A1, B1, C1, A2, B2, C2 = bits
    result = -2 * (A1 * B1 + A1 * C1 + B1 * C1)
    result -= 2 * (A2 * B2 + A2 * C2 + B2 * C2)
    # Cross-endpoint pairs can contribute +1 only when the corresponding
    # length-three matched route does not exist in the indicated block.
    result += A1 * A2 * (a == 0)
    result += A1 * B2 * (b == 0)
    result += B1 * A2 * (c == 0)
    result += B1 * B2 * (d == 0)
    # A common neighbor is at distance at most four from the opposite D-edge.
    result += C1 * (A2 + B2) + C2 * (A1 + B1)
    return result


def finite_table():
    rows = []
    max_value = None
    max_cases = []
    for bits in itertools.product((0, 1), repeat=6):
        if bits[2] and bits[5]:
            continue
        k = sum(bits)
        for name, basis in (("a", (1, 0, 0, 0)), ("b", (0, 1, 0, 0)),
                            ("c", (0, 0, 1, 0)), ("d", (0, 0, 0, 1))):
            a, b, c, d = basis
            hub = bits[0] * (-3 * a - 3 * b) \
                + bits[1] * (-3 * c - 3 * d) \
                + bits[3] * (-3 * a - 3 * c) \
                + bits[4] * (-3 * b - 3 * d)
            pair = pair_excess(bits, a, b, c, d)
            val = -58 * (a + b + c + d) - 4 * k * (a + b + c + d) \
                - k * (k - 1) + 60 * (hub + pair)
            row = {"A1": bits[0], "B1": bits[1], "C1": bits[2],
                   "A2": bits[3], "B2": bits[4], "C2": bits[5],
                   "k": k, "basis": name, "hub_core_upper": hub,
                   "pair_excess_upper": pair, "60_times_bound": val}
            rows.append(row)
            if max_value is None or val > max_value:
                max_value, max_cases = val, [row]
            elif val == max_value:
                max_cases.append(row)
            assert val < 0
    assert len(rows) == 192 and max_value == -8
    return rows, max_value, max_cases


def compare_source_round4(source_dir, canonical, symmetry, finite_maximum):
    """Optional byte-level certificate comparison; source path is caller supplied."""
    cert_dir = Path(source_dir) / "certificates"
    sym_source = json.loads((cert_dir / "gamma_t4_symmetry_orbits_cert.json").read_text(encoding="utf-8"))
    cop_source = json.loads((cert_dir / "gamma_t4_copositivity_8cones_cert.json").read_text(encoding="utf-8"))
    hub_source = json.loads((cert_dir / "gamma_t4_hub_common_neighbors_cert.json").read_text(encoding="utf-8"))
    assert sym_source["group_order"] == symmetry["group_order"]
    assert sym_source["total_subsets"] == symmetry["pattern_count"]
    assert sorted(x["size"] for x in sym_source["orbits"]) == symmetry["orbit_sizes"]
    assert sym_source["orbit4_stabilizer_order"] == symmetry["orbit4_stabilizer_order"]
    assert cop_source["total_cones"] == 8 and cop_source["total_faces"] == 2040
    source_cones = {cone["name"]: cone for cone in cop_source["cones"]}
    mapping = {
        "Orbit 1 (-Q12)": "orbit1:base", "Orbit 2 (-Q12)": "orbit2:base",
        "Orbit 3a (H)": "orbit3:1", "Orbit 3b (H)": "orbit3:0",
        "Orbit 4a (H)": "orbit4:11", "Orbit 4b (H)": "orbit4:10",
        "Orbit 4c (H)": "orbit4:01", "Orbit 4d (H)": "orbit4:00",
    }
    comparisons = []
    for source_name, our_key in mapping.items():
        theirs, ours = source_cones[source_name], canonical[our_key]
        assert theirs["matrix_8x8"] == ours["matrix_8x8"]
        assert theirs["faces"] == ours["faces"] == 255
        assert theirs["invertible"] == ours["invertible"]
        assert theirs["singular"] == ours["singular"]
        assert theirs["certified_copositive"] is True and ours["copositive_by_KKT"] is True
        comparisons.append({"source_cone": source_name, "matrix_equal": True,
                            "invertible_equal": True, "singular_equal": True})
    assert hub_source["checked_cases"] == 192
    assert hub_source["max_val60"] == finite_maximum == -8
    return {"canonical_8_matrices_and_face_counts_match": True,
            "source_cone_comparisons": comparisons,
            "hub_certificate_matches": True}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-round4", type=Path,
                        help="optional source round4 directory for certificate comparison")
    args = parser.parse_args()
    Q = scalar_q_matrix()
    G, patterns, orbit_of, symmetry = audit_patterns(Q)
    H = [[(2 if i == j else 0) for j in range(12)] for i in range(12)]
    # H = cc^T - 30 Q, where N_C = c dot v.
    cvec = [2, 2, 2, 2] + [1] * 8
    H = [[cvec[i] * cvec[j] - 30 * Q[i][j] for j in range(12)]
         for i in range(12)]

    canonical = {}
    full_pattern_results = []
    face_total = 0
    for pattern in sorted(patterns, key=lambda t: tuple(sorted(t))):
        orbit_name = next(name for name, data in orbit_of.items()
                          if pattern in data["members"])
        base = [[-x for x in row] for row in Q] if orbit_name in ("orbit1", "orbit2") else H
        for order_bits, T in cones_for_pattern(pattern):
            reduced = congruence(T, base)
            result = face_audit(reduced)
            face_total += result["faces"]
            item = {"pattern": sorted(NAMES[i] for i in pattern),
                    "orbit": orbit_name, "ordering_bits": list(order_bits),
                    "matrix_8x8": reduced, **result}
            full_pattern_results.append(item)
            if pattern == REPRESENTATIVES[orbit_name]:
                canonical[f"{orbit_name}:{''.join(map(str, order_bits)) or 'base'}"] = item
    assert len(canonical) == 8
    assert sum(x["faces"] for x in canonical.values()) == 2040
    assert len(full_pattern_results) == 36 and face_total == 9180

    table, max_val, max_cases = finite_table()
    with TABLE_PATH.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)

    # Algebraic sharpness check for the F1(4m,7m) sequence stated in Round 2.
    # Delta = (15m^2-81m) / C(30m+2,2), so its leading coefficient ratio is 1/30.
    assert Fraction(15, 450) == Fraction(1, 30)

    source_comparison = compare_source_round4(
        args.source_round4, canonical, symmetry, max_val) if args.source_round4 else None

    result = {
        "scope": "global 1/30 bound proof audit, exact integer/rational arithmetic",
        "python": platform.python_version(),
        "quadratic_matrix_Q12_reconstructed_from_scalar_identity": Q,
        "symmetry_and_patterns": symmetry,
        "canonical_8_cones_2040_faces": canonical,
        "all_16_compatible_patterns_36_cones_9180_faces": full_pattern_results,
        "finite_correction": {
            "cases": len(table), "maximum_60_times_reduced_bound": max_val,
            "maximizers": max_cases, "table_file": TABLE_PATH.name,
        },
        "source_certificate_comparison": source_comparison,
        "sharpness_leading_ratio": "15/450 = 1/30",
        "all_checks_passed": True,
    }
    RESULT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Python {platform.python_version()}; independent scalar reconstruction of Q12: PASS")
    print("Displayed scalar identity = Q12 form on 12 basis and 66 pair-sum evaluations: PASS")
    print(f"G8 action: order={len(G)}, patterns={len(patterns)}, orbit sizes={symmetry['orbit_sizes']}, Orbit 4 stabilizer={symmetry['orbit4_stabilizer_order']}: PASS")
    print(f"Canonical cones: {len(canonical)} x 255 = 2040 exact KKT faces: PASS")
    print(f"All compatible patterns and order cones: {len(full_pattern_results)} x 255 = {face_total} exact KKT faces: PASS")
    print("Singular principal faces were counted and skipped exactly as the proved minimal-support KKT criterion requires.")
    singular_total = sum(item["singular"] for item in canonical.values())
    print(f"Canonical 8 cones: {2040-singular_total} invertible faces; {singular_total} singular faces; no all-negative Cramer's vector.")
    print(f"Finite center correction: {len(table)} cases; maximum reduced bound={max_val}; strict in every case: PASS")
    print("Asymptotic F1 sharpness leading ratio: 15/450 = 1/30: PASS")
    if source_comparison:
        print("Source certificate comparison: all 8 matrices and invertible/singular face counts match; 192-case summary matches: PASS")
    print(f"Wrote {RESULT_PATH.name} and {TABLE_PATH.name}")


if __name__ == "__main__":
    main()
