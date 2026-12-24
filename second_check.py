#!/usr/bin/env python3
"""Second check of the face numbers, by triangulations instead of monomials.

Usage: python3 second_check.py [largest l]      (Python 3.8 or later, no packages, exact integers; default 6)

The 2l+2 points (1, codeword) of the chain code form a unimodular configuration. So every initial ideal of
its toric ideal is the Stanley-Reisner ideal of a regular triangulation of the points, and the normal fan of the
state polytope is the secondary fan (Sturmfels, Groebner bases and convex polytopes, Proposition 8.15). This
fan can be computed from the Gale dual, 2l+2 vectors in dimension l: it is the coarsest common refinement of
all cones that are spanned by l independent vectors of the Gale dual (Billera, Filliman and Sturmfels).

The program starts in one maximal cone of this fan and crosses walls until no new cone appears. It counts the
cones of every dimension: a cone of dimension j belongs to a face of dimension l-j of the state polytope. It
shares no code with verify.py. The last line is CONFIRMED, or the program stops with an error.
"""
import json
import sys
import time
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb, gcd
from pathlib import Path


def need(condition, text):
    if not condition:
        print("ERROR:", text)
        sys.exit(1)


def solve(columns, target):
    """The solution x of (columns) x = target, over the rationals; the columns are independent."""
    size = len(target)
    m = [[Fraction(col[i]) for col in columns] + [Fraction(target[i])] for i in range(size)]
    row = 0
    for j in range(len(columns)):
        k = next(i for i in range(row, size) if m[i][j] != 0)
        m[row], m[k] = m[k], m[row]
        m[row] = [x / m[row][j] for x in m[row]]
        for i in range(size):
            if i != row and m[i][j] != 0:
                m[i] = [x - m[i][j] * y for x, y in zip(m[i], m[row])]
        row += 1
    need(all(m[i][-1] == 0 for i in range(row, size)), "no solution")
    return [m[i][-1] for i in range(len(columns))]


def gale_dual(l):
    """Points: outside all circles, inside circle i only, inside the circles i and i+1. The affine relations
    between them are written in the coordinates that belong to the last l points."""
    first = [[1] + [0] * (l + 1)]
    for i in range(l + 1):
        first.append([1] + [int(k == i) for k in range(l + 1)])
    last = [[1] + [int(k in (i, i + 1)) for k in range(l + 1)] for i in range(l)]
    rows = [[] for _ in first]
    for point in last:
        for r, x in zip(rows, solve(first, point)):
            need(x.denominator == 1, "the relations are not integral")
            r.append(-int(x))
    return [tuple(r) for r in rows] + [tuple(int(i == k) for k in range(l)) for i in range(l)]


def inverse(rows):
    """Inverse of a square integer matrix and its determinant, or None if it is singular."""
    n = len(rows)
    m = [list(map(Fraction, r)) + [Fraction(int(i == j)) for j in range(n)] for i, r in enumerate(rows)]
    det = Fraction(1)
    for j in range(n):
        k = next((i for i in range(j, n) if m[i][j] != 0), None)
        if k is None:
            return None
        if k != j:
            m[j], m[k] = m[k], m[j]
            det = -det
        det *= m[j][j]
        m[j] = [x / m[j][j] for x in m[j]]
        for i in range(n):
            if i != j and m[i][j] != 0:
                f = m[i][j]
                m[i] = [x - f * y for x, y in zip(m[i], m[j])]
    return [r[n:] for r in m], det


def value(f, x):
    return sum(a * b for a, b in zip(f, x))


def dimension(vectors):
    """Rank of integer vectors: one vector after the other is reduced by the ones that were kept before."""
    kept = []
    for v in vectors:
        for j, u in kept:
            if v[j]:
                a, b = u[j], v[j]
                v = [a * x - b * y for x, y in zip(v, u)]
        j = next((i for i, x in enumerate(v) if x), None)
        if j is not None:
            kept.append((j, v))
    return len(kept)


class Fan:
    def __init__(self, l):
        self.l = l
        self.gale = gale_dual(l)
        self.functionals = []          # every wall of a simplicial cone lies in the kernel of one of these
        number = {}
        self.cones = []                # (bit mask of the signed functionals that are >= 0 on the cone, its l rays)
        for chosen in combinations(self.gale, l):
            result = inverse(chosen)
            if result is None:
                continue
            inv, det = result
            need(abs(det) == 1, "the configuration is not unimodular")
            mask = 0
            for i in range(l):         # column i of the inverse is 1 on ray i and 0 on the other rays
                f = tuple(int(inv[k][i]) for k in range(l))
                g = tuple(-x for x in f)
                if f in number:
                    mask |= 1 << (2 * number[f])
                elif g in number:
                    mask |= 1 << (2 * number[g] + 1)
                else:
                    number[f] = len(self.functionals)
                    self.functionals.append(f)
                    mask |= 1 << (2 * number[f])
            self.cones.append((mask, chosen))
        self.ray_number = {}
        self.rays = []
        self.known = {}

    def signed(self, bit):
        f = self.functionals[bit // 2]
        return f if bit % 2 == 0 else tuple(-x for x in f)

    def positive(self, p):
        """Bit masks of the signed functionals that are > 0 at p, and of those that are 0 there."""
        plus = zero = 0
        for i, f in enumerate(self.functionals):
            v = value(f, p)
            if v > 0:
                plus |= 1 << (2 * i)
            elif v < 0:
                plus |= 1 << (2 * i + 1)
            else:
                zero |= 3 << (2 * i)
        return plus, zero

    def chamber(self, containing):
        """The intersection of the given simplicial cones: its extreme rays, by adding one inequality at a time
        to the first cone, and its walls."""
        inequalities = 0
        for mask, _ in containing:
            inequalities |= mask
        if inequalities in self.known:             # the same cone, entered through another wall
            return self.known[inequalities]
        done, start = containing[0]
        rays = [tuple(r) for r in start]
        used = [self.signed(b) for b in range(2 * len(self.functionals)) if done >> b & 1]
        for b in range(2 * len(self.functionals)):
            if not (inequalities & ~done) >> b & 1:
                continue
            h = self.signed(b)
            val = {r: value(h, r) for r in rays}
            if min(val.values()) < 0:
                zeros = {r: frozenset(i for i, u in enumerate(used) if value(u, r) == 0) for r in rays}
                new = [r for r in rays if val[r] >= 0]
                for p in rays:
                    if val[p] <= 0:
                        continue
                    for q in rays:
                        if val[q] >= 0:
                            continue
                        common = zeros[p] & zeros[q]
                        if len(common) < self.l - 2 or any(common <= zeros[r] for r in rays if r != p and r != q):
                            continue
                        x = [val[p] * b2 - val[q] * a for a, b2 in zip(p, q)]
                        g = reduce(gcd, x)
                        new.append(tuple(a // g for a in x))
                rays = new
            used.append(h)
        numbers = []
        for r in rays:
            if r not in self.ray_number:
                self.ray_number[r] = len(self.rays)
                self.rays.append(r)
            numbers.append(self.ray_number[r])
        walls = {}
        for b in range(2 * len(self.functionals)):
            if inequalities >> b & 1:
                h = self.signed(b)
                on = [k for k in numbers if value(h, self.rays[k]) == 0]
                if len(on) >= self.l - 1 and dimension([self.rays[k] for k in on]) == self.l - 1:
                    walls[b] = sum(1 << k for k in on)
        self.known[inequalities] = sum(1 << k for k in numbers), walls
        return self.known[inequalities]

    def explore(self):
        l = self.l
        p = [(-1) ** k * (3 ** (k + 7) + 5 * k * k + 1) for k in range(l)]        # any point in general position
        plus, zero = self.positive(p)
        need(zero == 0, "the starting point is not in general position")
        first, walls = self.chamber([c for c in self.cones if c[0] & ~plus == 0])
        chambers = {first: walls}
        todo = [first]
        crossed = {}
        while todo:
            here = todo.pop()
            for bit, wall in chambers[here].items():
                crossed[wall] = crossed.get(wall, 0) + 1
                if crossed[wall] > 1:
                    continue
                inside = [self.rays[k] for k in range(len(self.rays)) if wall >> k & 1]
                p = [sum(x) for x in zip(*inside)] if inside else [0] * l
                plus, zero = self.positive(p)
                containing = []
                for mask, rays in self.cones:
                    if mask & ~(plus | zero) == 0 and not mask >> bit & 1:
                        # p lies on the wall. If p is on the boundary of this cone, it has to be on the same wall
                        need(mask & zero & ~(3 << (bit - bit % 2)) == 0, "a cone that ends inside a wall")
                        containing.append((mask, rays))
                there, walls = self.chamber(containing)
                need(wall & ~there == 0, "the wall does not belong to the new cone")
                if there not in chambers:
                    chambers[there] = walls
                    todo.append(there)
                need(wall in chambers[there].values(), "the wall is not a wall of the new cone")
        need(all(v == 2 for v in crossed.values()), "a wall without a second side")
        return chambers

    def face_numbers(self):
        chambers = self.explore()
        dims = {}
        for whole, walls in chambers.items():
            local = {whole}
            todo = [whole]
            while todo:
                f = todo.pop()
                for w in walls.values():
                    g = f & w
                    if g not in local:
                        local.add(g)
                        todo.append(g)
            for f in local:
                if f not in dims:
                    inside = [self.rays[k] for k in range(len(self.rays)) if f >> k & 1]
                    dims[f] = dimension(inside) if inside else 0
        count = [0] * (self.l + 1)
        for d in dims.values():
            count[self.l - d] += 1
        used = 0
        for whole in chambers:
            used |= whole
        normals = sorted(self.rays[k] for k in range(len(self.rays)) if used >> k & 1)
        simplicial = all(bin(whole).count("1") == self.l for whole in chambers)
        return count, normals, simplicial


def main():
    begin = time.time()
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    data = json.loads((Path(__file__).resolve().parent / "face_numbers.json").read_text())
    for l in range(1, top + 1):
        fan = Fan(l)
        count, normals, simplicial = fan.face_numbers()
        roots = set()
        for i in range(l):
            for j in range(i, l):
                v = tuple(int(i <= k <= j) for k in range(l))
                roots.update((v, tuple(-x for x in v)))
        need(roots <= set(normals), "an interval direction is missing")
        need(sum((-1) ** k * f for k, f in enumerate(count)) == 1, "Euler's relation")
        delannoy = [comb(l, k) * comb(2 * l - k, l) for k in range(l + 1)]
        need((count == delannoy) == (l <= 3), "comparison with the conjecture for l = %d" % l)
        if str(l) in data["face_numbers"]:
            need(count == data["face_numbers"][str(l)], "face numbers for l = %d: %s" % (l, count))
            need([list(v) for v in normals] == data["facet_normals"][str(l)], "facet normals for l = %d" % l)
        print("l = %d: %5d simplicial cones, face numbers %s, %s, facets %d = %d + %d, %s" % (
            l, len(fan.cones), count, "as conjectured" if count == delannoy else "conjectured " + str(delannoy),
            count[l - 1], l * (l + 1), count[l - 1] - l * (l + 1), "simple" if simplicial else "not simple"), flush=True)
    print("%.1f seconds" % (time.time() - begin))
    print("CONFIRMED")


if __name__ == "__main__":
    main()
