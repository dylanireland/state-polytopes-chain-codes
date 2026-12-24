#!/usr/bin/env python3
"""The state polytope of the code of a chain of l+1 circles, from the definitions.

Usage: python3 verify.py [largest l in part 1]     (Python 3.8 or later, no packages, whole numbers only; default 5)

Codewords: 0, the single circles {i} for 1 <= i <= l+1, and the pairs {i,i+1} for 1 <= i <= l.
A monomial of degree (m, v) is a multiset of m codewords with the sum v. The toric ideal is spanned by the
differences of monomials of the same degree. The polytope S is the Minkowski sum of the convex hulls of the
sets of all monomials of degree b, where b runs through the degrees of the primitive binomials. It is a state
polytope (Sturmfels, Groebner bases and convex polytopes, Theorem 7.15 and Proposition 8.11). A monomial is
written as the vector of the exponents of the l pairs; this is an affine isomorphism on S.

1. For l <= 5 (l = 6 takes half a minute) it finds the primitive binomials by trying all pairs of disjoint sets
   of codewords.
   (This is enough: the matrix of the codewords is totally unimodular, so all exponents are 0 or 1.) Then it
   finds all facets and all face numbers of S, and compares them with face_numbers.json and with the numbers in
   the conjecture.
2. For l <= 12 it checks the proof of the theorem: it lists the monomials of the degrees (a), (b), (c), and it
   checks that the l(l+1) interval vectors and all vectors d_i + d_j with j - i = 3, 5, 7, ... are normal
   vectors of facets.

The last line is CONFIRMED, or the program stops with an error.
"""
import itertools
import json
import math
import os
import sys
import time


def stop(text):
    print("ERROR: " + text)
    sys.exit(1)


def codewords(l):
    """The zero word first, then the single circles, then the pairs."""
    return [()] + [(i,) for i in range(1, l + 2)] + [(i, i + 1) for i in range(1, l + 1)]


def degree(monomial, l):
    v = [0] * (l + 1)
    for word in monomial:
        for i in word:
            v[i - 1] += 1
    return len(monomial), tuple(v)


def pairs(monomial, l):
    """Exponents of the l pairs in a monomial."""
    return tuple(sum(1 for word in monomial if word == (i, i + 1)) for i in range(1, l + 1))


def fiber(l, deg):
    """All monomials of the given degree: multisets of codewords, chosen in the order of the list."""
    words = codewords(l)
    found = []

    def extend(first, left, rest, chosen):
        if left == 0:
            if not any(rest):
                found.append(chosen)
            return
        if sum(rest) > 2 * left:
            return
        for k in range(first, len(words)):
            if all(rest[i - 1] for i in words[k]):
                new = list(rest)
                for i in words[k]:
                    new[i - 1] -= 1
                extend(k, left - 1, new, chosen + (words[k],))

    extend(0, deg[0], list(deg[1]), ())
    return found


def primitive_binomials(l):
    """All primitive binomials x^U - x^V, as pairs of disjoint sets of codewords."""
    groups = {}
    for size in range(1, l + 2):
        for U in itertools.combinations(codewords(l), size):
            groups.setdefault(degree(U, l), []).append(frozenset(U))
    found = []
    for deg in sorted(groups):
        for U, V in itertools.combinations(groups[deg], 2):
            if not U & V and not any((a <= U and b <= V) or (a <= V and b <= U) for a, b in found):
                found.append((U, V))
    return found


def gcd(numbers):
    g = 0
    for x in numbers:
        g = math.gcd(g, x)
    return g


def rank(vectors):
    """Rank over the rationals, by elimination with whole numbers."""
    rows = [list(v) for v in vectors if any(v)]
    r = 0
    while rows:
        p = rows.pop()
        r += 1
        j = next(i for i, x in enumerate(p) if x)
        new = []
        for q in rows:
            if q[j]:
                q = [p[j] * b - q[j] * a for a, b in zip(p, q)]
                g = gcd(q)
                if not g:
                    continue
                q = [x // g for x in q]
            new.append(q)
        rows = new
    return r


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def normal(vectors, l):
    """The primitive vector orthogonal to l-1 vectors, or None if they are dependent."""
    pivots, basis = [], []
    for row in vectors:
        row = list(row)
        for p, b in zip(pivots, basis):
            if row[p]:
                f, g = b[p], row[p]
                row = [f * x - g * y for x, y in zip(row, b)]
        if not any(row):
            return None
        g = gcd(row)
        row = [x // g for x in row]
        p = next(i for i, x in enumerate(row) if x)
        for k, b in enumerate(basis):
            if b[p]:
                new = [row[p] * x - b[p] * y for x, y in zip(b, row)]
                g = gcd(new)
                basis[k] = [x // g for x in new]
        pivots.append(p)
        basis.append(row)
    free = next(i for i in range(l) if i not in pivots)
    scale = 1
    for p, b in zip(pivots, basis):
        scale = scale * abs(b[p]) // math.gcd(scale, b[p])
    c = [0] * l
    c[free] = scale
    for p, b in zip(pivots, basis):
        c[p] = -b[free] * scale // b[p]
    g = gcd(c)
    return tuple(x // g for x in c)


def face(c, fibers):
    """The points of every fiber on which c is smallest."""
    result = []
    for points in fibers:
        low = min(dot(c, v) for v in points)
        result.append([v for v in points if dot(c, v) == low])
    return result


def face_dimension(chosen):
    """Dimension of a face of S: the rank of the differences inside the fibers."""
    return rank([minus(v, part[0]) for part in chosen for v in part[1:]])


def intervals(l):
    result = []
    for i in range(1, l + 1):
        for j in range(i, l + 1):
            v = tuple(int(i <= k <= j) for k in range(1, l + 1))
            result += [v, tuple(-x for x in v)]
    return result


def facets(l, fibers, directions):
    """All facet normals of S. The linear space of a face of S is spanned by primitive binomials: if u and v lie
    in one fiber and both minimize c, write u - v as a sum of primitive vectors that agree in sign with u - v.
    Adding one of them to v stays in the fiber, so c is not negative on any of them, and the sum of these values
    is 0. So every facet normal is orthogonal to l-1 independent primitive vectors."""
    candidates = set()
    for chosen in itertools.combinations(directions, l - 1):
        c = normal(chosen, l)
        if c is not None:
            candidates.add(c)
            candidates.add(tuple(-x for x in c))
    return sorted(c for c in candidates if face_dimension(face(c, fibers)) == l - 1)


def face_numbers(l, fibers, normals):
    """All faces as intersections of facets. A face is stored as the set of its points in every fiber."""
    place = {}
    for k, part in enumerate(fibers):
        for v in part:
            place[k, v] = len(place)
    whole = [sum(1 << place[k, v] for v in part) for k, part in enumerate(fibers)]
    masks = [sum(1 << place[k, v] for k, part in enumerate(face(c, fibers)) for v in part) for c in normals]
    seen = {sum(whole)}
    todo = [sum(whole)]
    while todo:
        old = todo.pop()
        for mask in masks:
            new = old & mask
            if new not in seen and all(new & w for w in whole):
                seen.add(new)
                todo.append(new)
    count = [0] * (l + 1)
    for f in seen:
        count[l - rank([c for c, mask in zip(normals, masks) if f & mask == f])] += 1
    return count


def delannoy(l):
    """Delannoy paths from (0,0) to (l,l) with k diagonal steps, counted one step at a time."""
    ways = {(0, 0): [1] + [0] * l}
    for x in range(l + 1):
        for y in range(l + 1):
            if x or y:
                total = [0] * (l + 1)
                for dx, dy in ((1, 0), (0, 1), (1, 1)):
                    for k, a in enumerate(ways.get((x - dx, y - dy), ())):
                        if a:
                            total[k + dx * dy] += a
                ways[x, y] = total
    return ways[l, l]


def part_1(top, data):
    print("circles  primitive binomials  face numbers of the state polytope, numbers in the conjecture")
    for l in range(1, top + 1):
        binomials = primitive_binomials(l)
        sizes = [len(U) for U, V in binomials]
        by_size = [sizes.count(s) for s in range(2, max(sizes) + 1)]
        if l == 5 and by_size != [9, 11, 3]:
            stop("Table 1 of the source has 9 quadratic, 11 cubic and 3 quartic binomials")
        fibers = [[pairs(m, l) for m in fiber(l, d)] for d in sorted({degree(U, l) for U, V in binomials})]
        if any(len(set(part)) < len(part) for part in fibers):
            stop("two monomials with the same exponents of the pairs")
        normals = facets(l, fibers, sorted({minus(pairs(U, l), pairs(V, l)) for U, V in binomials}))
        numbers = face_numbers(l, fibers, normals)
        if sum((-1) ** k * f for k, f in enumerate(numbers)) != 1:
            stop("Euler's relation")
        if numbers != data["face_numbers"][str(l)] or [list(c) for c in normals] != data["facet_normals"][str(l)]:
            stop("the data file has other numbers for l = %d: %s" % (l, numbers))
        expected = delannoy(l)
        if (numbers == expected) != (l <= 3):
            stop("comparison with the conjecture for l = %d" % l)
        print("%4d     %-19s  %s %s %s" % (l + 1, by_size, numbers, "=" if numbers == expected else "is not", expected),
              flush=True)


def part_2():
    def word(*parts):
        return tuple(sorted(parts, key=lambda p: (len(p), p)))

    def unit(l, *places):
        return tuple(places.count(k) for k in range(1, l + 1))

    for l in range(1, 13):
        fibers = []
        for k in range(1, l + 1):
            if set(fiber(l, degree(((k,), (k + 1,)), l))) != {word((k,), (k + 1,)), word((), (k, k + 1))}:
                stop("fiber (a)")
            fibers.append([unit(l), unit(l, k)])
        for k in range(1, l):
            if set(fiber(l, degree(((k, k + 1), (k + 2,)), l))) != {word((k, k + 1), (k + 2,)),
                                                                   word((k,), (k + 1, k + 2))}:
                stop("fiber (b)")
            fibers.append([unit(l, k), unit(l, k + 1)])
        normals = set(intervals(l))
        if len(normals) != l * (l + 1) or any(face_dimension(face(c, fibers)) != l - 1 for c in normals):
            stop("interval vectors for l = %d" % l)
        for i in range(1, l + 1):
            for j in range(i + 3, l + 1, 2):
                r = (j - i + 1) // 2
                points = [pairs(m, l) for m in fiber(l, (r + 1, tuple(int(i <= k <= j + 1) for k in range(1, l + 2))))]
                formula = [unit(l, *([i + 2 * p for p in range(q)] + [i + 2 * p + 1 for p in range(q, r)]))
                           for q in range(r + 1)]
                if len(points) != r + 1 or set(points) != set(formula):
                    stop("fiber (c)")
                c = unit(l, i, j)
                if c in normals or face_dimension(face(c, fibers + [points])) != l - 1:
                    stop("the vector d_%d + d_%d for l = %d" % (i, j, l))
                normals.add(c)
        if len(normals) != l * (l + 1) + (l - 2) ** 2 // 4:
            stop("number of facets in the theorem")
    print("the facets in the proof of the theorem: right for l <= 12")


if __name__ == "__main__":
    start = time.time()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "face_numbers.json")) as handle:
        table = json.load(handle)
    part_1(int(sys.argv[1]) if len(sys.argv) > 1 else 5, table)
    part_2()
    print("%.1f seconds" % (time.time() - start))
    print("CONFIRMED")
