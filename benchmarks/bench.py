"""Ten exact tables. Run: python3 -m benchmarks.bench (about a minute;
the n=4 depth<=4 level dominates)."""
import time
from collections import Counter

from krwdepth.core import (
    compose, compose_mixed, counting_bound_depth, depends_on, depth_levels,
    depth_of, distribution, family, has_literal_restriction, is_affine,
    is_monotone, leaf_sizes, mux_table, positive_literals, restrict,
    sensitivity, weight,
)


def main():
    t0 = time.time()
    L2 = depth_levels(2, 2)
    L3 = depth_levels(3, 4)
    print("== 1. Census D(f), n=2,3,4 ==")
    print("n=2", sorted(distribution(2, L2).items()))
    print("n=3", sorted(distribution(3, L3).items()))
    L4 = depth_levels(4, 4)
    print("level sizes n=4", [len(s) for s in L4])
    dist4 = Counter()
    for f in range(65536):
        d = depth_of(f, L4)
        dist4[5 if d is None else d] += 1
    print("n=4 (depth 5 = not in level 4; construction in table 2)",
          sorted(dist4.items()))

    print("== 2. Extremal functions ==")
    ext3 = [f for f in range(256) if depth_of(f, L3) == 4]
    print("n=3 D=4 count", len(ext3), "weights",
          Counter(weight(f) for f in ext3),
          "affine", sum(is_affine(f, 3) for f in ext3))
    rem4 = [f for f in range(65536) if f not in L4[4]]
    print("n=4 D=5 count", len(rem4), "weights",
          Counter(weight(f) for f in rem4),
          "affine", sum(is_affine(f, 4) for f in rem4))
    # Depth-5 construction: f = (f + point p) AND (not point p), p not in f,
    # first factor in level 4, second is a clause of depth 2.
    ok = sum(any(not (f >> p) & 1 and (f | (1 << p)) in L4[4]
                 for p in range(16)) for f in rem4)
    print("n=4 extremal with add-a-point depth-5 construction", ok, "/", len(rem4))
    best = Counter(min(max(depth_of(restrict(f, 4, v, 0), L3),
                           depth_of(restrict(f, 4, v, 1), L3))
                       for v in range(4)) for f in rem4)
    print("n=4 extremal best Shannon restriction max-depth", dict(best))

    def d4(f):
        d = depth_of(f, L4)
        return 5 if d is None else d

    print("== 3. Composition census f o g, f,g 2-variable ==")
    rows = [(depth_of(f, L2), depth_of(g, L2), d4(compose(f, g)), f, g)
            for f in range(16) for g in range(16)]
    print("defect D(f)+D(g)-D(f o g)", Counter(a + b - c for a, b, c, _, _ in rows))
    nonconst = [r for r in rows if r[3] not in (0, 15) and r[4] not in (0, 15)]
    print("both nonconstant: pairs", len(nonconst),
          "defects", Counter(a + b - c for a, b, c, _, _ in nonconst))
    print("self-composition (f, D(f), D(f o f))",
          [(f, depth_of(f, L2), d4(compose(f, f))) for f in range(16)])

    print("== 4. Triple self-composition bounds, 2-variable f ==")
    for f in range(16):
        if f in (0, 15):
            continue
        lower = d4(compose(f, f)) if has_literal_restriction(f, 2) else 0
        print("f", f, "D(f)", depth_of(f, L2),
              "lower (restrict to f o f)", lower,
              "upper 3*D(f)", 3 * depth_of(f, L2))

    print("== 5. Leaf size L(f) and (D, L) Pareto, n=2,3 ==")
    for n, levels in ((2, L2), (3, L3)):
        sizes = leaf_sizes(n)
        print("n", n, "L dist", sorted(Counter(sizes).items()),
              "(D,L)", sorted(Counter(
                  (depth_of(f, levels), sizes[f])
                  for f in range(1 << (1 << n))).items()))

    print("== 6. Ablations, n=3 ==")
    mono_levels = depth_levels(3, 6, base=positive_literals(3))
    mono = [f for f in range(256) if is_monotone(f, 3)]
    print("monotone functions", len(mono),
          "penalty D_mono-D", Counter(depth_of(f, mono_levels) - depth_of(f, L3)
                                      for f in mono))
    not_levels = depth_levels(3, 7, base=positive_literals(3),
                              ops=("and", "or", "not"))
    print("NOT-gate-costs-1 dist", sorted(distribution(3, not_levels).items()),
          "penalty", Counter(depth_of(f, not_levels) - depth_of(f, L3)
                             for f in range(256)))
    nc_levels = depth_levels(3, 5, constants=False)
    print("no constant leaves dist", sorted(distribution(3, nc_levels).items()))

    print("== 7. Sensitivity vs depth, n=3 ==")
    print(sorted(Counter((sensitivity(f, 3), depth_of(f, L3))
                         for f in range(256)).items()))

    print("== 8. Structured families ==")
    L5 = depth_levels(5, 3)
    print("level sizes n=5", [len(s) for s in L5],
          "fraction D<=3 of 2^32", len(L5[3]) / 2 ** 32)
    for kind in ("and", "or", "parity", "maj", "thr2", "exact1"):
        print(kind, "D n=3", depth_of(family(3, kind), L3),
              "D n=4", d4(family(4, kind)),
              "D n=5 <=3?", depth_of(family(5, kind), L5))
    print("mux IND_1 D", depth_of(mux_table(), L3))

    print("== 9. Mixed composition f(g,h), f,g 2-var, h 3-var (5 vars) ==")
    rows9 = []
    for f in range(16):
        for g in range(16):
            for h in range(256):
                out = compose_mixed(f, [(g, 2), (h, 3)])
                upper = depth_of(f, L2) + max(depth_of(g, L2), depth_of(h, L3))
                rows9.append((upper, depth_of(out, L5), f, g, h))
    exact = [r for r in rows9 if r[1] is not None]
    print("total", len(rows9), "exact D<=3", len(exact),
          "defect vs substitution upper (exact cases)",
          Counter(u - l for u, l, *_ in exact))
    essential = [r for r in exact
                 if depends_on(r[2], 2, 0) and depends_on(r[2], 2, 1)
                 and r[3] not in (0, 15) and r[4] not in (0, 255)]
    print("essential exact cases", len(essential),
          "defects", Counter(u - l for u, l, *_ in essential))
    print("not in level 3 (D>=4) by upper bound",
          Counter(u for u, l, *_ in rows9 if l is None))

    print("== 10. 3-variable self-composition bounds + counting bound ==")
    sizes3 = leaf_sizes(3)
    print("D(f) -> (count, lower D(f o f)>=D(f) via literal restriction, "
          "upper 2D(f), leaf upper L(f)^2 max)")
    for d in range(5):
        fs = [f for f in range(256) if depth_of(f, L3) == d]
        print(d, len(fs),
              sum(has_literal_restriction(f, 3) for f in fs),
              2 * d, max(sizes3[f] ** 2 for f in fs))
    for n in (4, 8, 16, 32):
        print("counting: some", n, "-var function has D >",
              counting_bound_depth(n))
    print("total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
