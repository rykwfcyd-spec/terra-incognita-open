"""Run within the study folder with Python 3.10+ and NumPy. No network use."""

import os
from math import comb

# Keep the small dense products on a single BLAS thread in this process.
os.environ["OPENBLAS_NUM_THREADS"] = "1"

if not __debug__:
    raise SystemExit("Run Python without -O or -OO. This verifier requires assertions.")

from examples import (
    certify_four, certify_triples, precision_bound, precision_of_triple_model,
    record_count,
)
from model import (
    BASE, BASIS, C, D_PLUS, EIGHT, EVEN, EXTRA, EZ, G, H, NINE, ODD,
    ORDINARY, SEVEN, SITES, X, canonical, shift, subsets,
)
from systems import coefficients, relations
from verify import (
    certify_faces, certify_hulls, certify_score, certify_split, certify_upper,
    certify_waiting,
)


def split_at_nine():
    """Account for every site subset used by either side of the argument."""
    words = set(G + H + [ODD])
    omissions = {h: set() for h in H[1:]}
    seen = set()
    trials = subsets(SITES, 8)
    for sites in trials:
        left = tuple(9-i for i in reversed(sites) if i < 9)
        right = tuple(i-9 for i in sites if i > 9)
        if 9 in sites:
            if len(left) <= len(right):
                left = (0,) + left
            else:
                right = (0,) + right
        assert left in words and right in words
        key = canonical(left, right)
        assert key == canonical((), sites)
        seen.add(key)
        # A dual basis perturbation can change only h and the full odd half.
        for h in H[1:]:
            if left in (h, ODD) and right in (h, ODD):
                omissions[h].add(key)
    assert all(keys == {canonical(h, h)} for h, keys in omissions.items())
    assert seen == SEVEN | EIGHT and len(trials) == 1981 and len(seen) == 778
    fixed = set()
    for h in H[1:]:
        agreement = {canonical(h, c) for c in C}
        both = {canonical(x, y) for x in G+[h] for y in G+[h]}
        assert agreement <= set(ORDINARY) and len(agreement) == 10
        assert both & EIGHT == agreement | {canonical(h, h)}
        assert not fixed & agreement
        fixed.update(agreement)
    assert len(fixed) == 40
    print("Center splits:", len(trials), "subsets including the empty one,",
          len(seen), "classes. Each omission affects just its named pattern.")


def patterns():
    assert len(SITES) == 11 and SITES == tuple(sorted({9-i for i in ODD} |
                                                       {9+i for i in ODD} | {9}))
    assert (-1,) in SEVEN and len(SEVEN) - 1 == 696
    missing = [i for i in range(1, 19) if (i,) not in SEVEN]
    assert missing == [11, 13, 15, 17]
    assert (3,) in G and (8,) in D_PLUS and canonical((3,), (8,)) == (11,)
    assert len(EIGHT) == 81 and len(BASE) == 4 and len(NINE) == 9
    assert BASE <= NINE <= EIGHT
    assert len(EXTRA) == 16 and len(ORDINARY) == 61
    assert not EXTRA & BASE and len(EIGHT-BASE) == 77
    split_at_nine()
    omissions = [(9-j, 9, 9+j) for j in ODD]
    omissions += [(2, 14, 18), (2, 10, 16), (4, 10, 14), (6, 10, 18)]
    retained = [tuple(sorted(set(SITES) - set(h))) for h in omissions]
    assert all(len(t) == 8 for t in retained)
    assert {canonical((), t) for t in retained} == NINE
    assert [canonical((), t) in BASE for t in retained] == [True]*4+[False]*5
    print("11 sites with unit tau=2^-12", *SITES)
    print("696 nonempty classes through order 7 plus 9 of 81 patterns of order 8.")
    print("Unobserved pair gaps within the span:", *missing)
    pairs = [(a, a) for a in reversed(H)]
    pairs += [(H[i], C[j]) for i, j in ((1, 1), (1, 7), (2, 8), (3, 6))]
    for (u, v), omitted, points in zip(pairs, omissions, retained, strict=True):
        assert set(points) == {9-t for t in u} | {9+t for t in v}
        label = ["(indispensable)"] if canonical(u, v) in BASE else []
        print("  omit", *omitted, "->", *points, *label)
    assert all(canonical(x, y) in SEVEN for x in G for y in G)
    words = set(G + D_PLUS + H + [ODD])
    inputs = BASIS + [EZ]
    assert len(set(inputs)) == 47 and set(inputs) <= words and ODD not in inputs
    assert all(shift(t) in words for t in inputs)
    # The 47 prescribed input-output pairings are symmetric for one step.
    assert all(canonical(shift(u), v) == canonical(u, shift(v))
               for u in inputs for v in inputs)
    # Inserting the middle color on either half describes the same event.
    assert all(canonical((0,)+g, d) == canonical(g, (0,)+d)
               for g in G if not g or g[0] for d in D_PLUS if not d or d[0])
    assert all(shift(t) != ODD for t in BASIS) and shift(EZ) == ODD
    assert all((0,)+u in G for u in G if u and u[0])
    assert all((0,)+u in D_PLUS for u in D_PLUS if u and u[0])
    assert all(tuple(j-1 for j in u) in BASIS+[EZ] for u in words if u and u[0])
    assert set(D_PLUS) == set(subsets((0,)+EVEN, 5))
    assert len(set(BASIS)) == len(BASIS) == 46
    first = set(subsets(ODD[:-1], 4)) | set(subsets((0,)+EVEN, 3)) | {(0, 2, 4, 6)}
    last = {tuple(j-1 for j in h) for h in H[1:]}
    assert len(first) == 42 and len(last) == 4 and first | last == set(BASIS)
    assert len(X) == 14 and len(G) == 52 and len(D_PLUS) == 32
    coefficients()
    relations(())
    assert comb(77, 4) == 1353275 and comb(61, 4) == 521855
    print("Spans: 46 inputs, 52 color words. Four indispensable patterns.", flush=True)


def identification():
    """Sufficiency and precision using only the two plain JSON witnesses."""
    certify_triples()
    certify_four()
    patterns()
    weights = certify_score()
    precision_of_triple_model(weights)
    record_count()
    precision_bound()
    print("Identification and precision checks passed. Minimality requires",
          "the separate lower-bound checks.", flush=True)


def main():
    identification()
    certify_upper()
    certify_waiting()
    certify_faces()
    hard = certify_hulls()
    certify_split(hard)
    print("All certificates passed. Analytic implications are in PROOF.md.")


if __name__ == "__main__":
    main()
