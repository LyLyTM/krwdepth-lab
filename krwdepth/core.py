"""Exact De Morgan formula depth for small Boolean functions.

Convention (stated explicitly because the source abstract does not fix it):
leaves are literals x_i, not x_i and the two constants, all of depth 0;
an AND/OR gate has depth 1 + max(depth of its two children).
D(f) is the minimum depth.  Truth tables are ints: bit x is f(x),
variable i is bit i of x.
"""
from collections import Counter
import math


def full_mask(n):
    return (1 << (1 << n)) - 1


def literals(n):
    out = []
    for i in range(n):
        t = sum(1 << x for x in range(1 << n) if (x >> i) & 1)
        out += [t, full_mask(n) ^ t]
    return out


def positive_literals(n):
    return literals(n)[::2]


def depth_levels(n, max_depth, base=None, ops=("and", "or"), constants=True):
    """levels[d] = set of truth tables with D <= d (for the given leaf/ops model).

    Only AND pairs are enumerated when OR is also present and the base is
    closed under complement: a OR b = not(not a AND not b).
    """
    full = full_mask(n)
    start = set(literals(n) if base is None else base)
    if constants:
        start |= {0, full}
    levels = [set(start)]
    symmetric = all((full ^ f) in start for f in start)
    for _ in range(max_depth):
        prev = sorted(levels[-1])
        new = set(prev)
        add = new.add
        if "not" in ops:
            for a in prev:
                add(full ^ a)
        if "and" in ops and "or" in ops and symmetric:
            for i, a in enumerate(prev):
                for b in prev[i:]:
                    h = a & b
                    add(h)
                    add(full ^ h)
        else:
            for a in prev:
                for b in prev:
                    if "and" in ops:
                        add(a & b)
                    if "or" in ops:
                        add(a | b)
        levels.append(new)
        if len(new) == 1 << (1 << n):
            break
    return levels


def depth_of(f, levels):
    for d, s in enumerate(levels):
        if f in s:
            return d
    return None


def distribution(n, levels):
    return Counter(depth_of(f, levels) for f in range(1 << (1 << n)))


def compose(f, g, nf=2, ng=2):
    """f o g: each variable of f is replaced by g on a fresh block of ng vars."""
    out = 0
    for x in range(1 << (nf * ng)):
        bits = 0
        for i in range(nf):
            block = (x >> (i * ng)) & ((1 << ng) - 1)
            bits |= ((g >> block) & 1) << i
        if (f >> bits) & 1:
            out |= 1 << x
    return out


def compose_mixed(f, inners):
    """f(g_1, ..., g_k) where inners = [(table, nvars), ...] on disjoint blocks."""
    total = sum(n for _, n in inners)
    out = 0
    for x in range(1 << total):
        bits, shift = 0, 0
        for i, (g, ng) in enumerate(inners):
            block = (x >> shift) & ((1 << ng) - 1)
            bits |= ((g >> block) & 1) << i
            shift += ng
        if (f >> bits) & 1:
            out |= 1 << x
    return out


def leaf_sizes(n):
    """Exact minimum leaf count L(f) for all n-variable f (n <= 3 feasible).

    Constants and literals cost 1 leaf.  Relaxation over all pairs is exact:
    L(a AND b), L(a OR b) <= L(a) + L(b), iterated to a fixed point.
    """
    total = 1 << (1 << n)
    inf = 10 ** 9
    size = [inf] * total
    for t in literals(n):
        size[t] = 1
    size[0] = size[full_mask(n)] = 1
    changed = True
    while changed:
        changed = False
        known = [f for f in range(total) if size[f] < inf]
        for a in known:
            for b in known:
                c = size[a] + size[b]
                for h in (a & b, a | b):
                    if c < size[h]:
                        size[h] = c
                        changed = True
    return size


def restrict(f, n, var, val):
    """Truth table of f with variable var fixed to val (n-1 variables)."""
    others = [i for i in range(n) if i != var]
    out = 0
    for y in range(1 << (n - 1)):
        x = val << var
        for j, v in enumerate(others):
            x |= ((y >> j) & 1) << v
        if (f >> x) & 1:
            out |= 1 << y
    return out


def weight(f):
    return bin(f).count("1")


def is_affine(f, n):
    f0 = f & 1
    return all(
        ((f >> x) & 1) ^ ((f >> y) & 1) ^ ((f >> (x ^ y)) & 1) ^ f0 == 0
        for x in range(1 << n) for y in range(1 << n)
    )


def is_monotone(f, n):
    return all(
        not ((f >> x) & 1) or ((f >> y) & 1)
        for x in range(1 << n) for y in range(1 << n) if x & ~y == 0
    )


def sensitivity(f, n):
    return max(
        sum(1 for i in range(n) if ((f >> x) & 1) != ((f >> (x ^ (1 << i))) & 1))
        for x in range(1 << n)
    )


def depends_on(f, n, var):
    return any(((f >> x) & 1) != ((f >> (x ^ (1 << var))) & 1)
               for x in range(1 << n))


def has_literal_restriction(f, n):
    """True if fixing n-1 variables leaves a (possibly negated) literal.

    Then D(f o f) >= D(f): restrict every inner copy to that literal.
    Restriction never increases formula depth (constant leaves have depth 0).
    """
    for keep in range(n):
        others = [i for i in range(n) if i != keep]
        for mask in range(1 << (n - 1)):
            vals = []
            for kv in (0, 1):
                x = kv << keep
                for j, o in enumerate(others):
                    x |= ((mask >> j) & 1) << o
                vals.append((f >> x) & 1)
            if vals[0] != vals[1]:
                return True
    return False


def family(n, kind):
    out = 0
    for x in range(1 << n):
        w = bin(x).count("1")
        v = {
            "and": w == n,
            "or": w > 0,
            "parity": w % 2 == 1,
            "maj": 2 * w > n,
            "thr2": w >= 2,
            "exact1": w == 1,
        }[kind]
        if v:
            out |= 1 << x
    return out


def mux_table():
    """IND_1: address x2 selects between data x0 (0) and x1 (1)."""
    return sum(1 << x for x in range(8) if ((x >> 1) & 1 if (x >> 2) & 1 else x & 1))


def counting_bound_depth(n):
    """Largest d such that #formulas of depth <= d is < #functions.

    Crude count: at most 2^d leaves, each leaf 2n+2 choices, at most
    4^(2^d) binary tree shapes, gate labels at most 2^(2^d).
    Returns d with log2(count) < 2^n, i.e. some function has D > d.
    """
    d = 0
    while (2 ** (d + 1)) * (math.log2(2 * n + 2) + 3) < 2 ** n:
        d += 1
    return d
