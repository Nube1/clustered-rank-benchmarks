"""Exact finite-sample distribution of the restricted cluster-constant AUROC maximum.

The maximum of Proposition 3 depends on the labels only through the occupancy table

    n[m, a] = number of clusters of size m carrying a positive items,

because

    C_max = 1/2 + D(n) / (2 K (N - K)),    D(n) = sum over r < s of |m_s a_r - m_r a_s|,

and every term of D is a function of the unordered multiset of (m_r, a_r) pairs. Summing the
integer labelling weight w(n) over tables with a common D therefore gives the exact null law

    P(z) = sum_n w(n) z^{D(n)} / sum_n w(n),

under either of two margin schemes:

  global         a single positive total K is fixed across all items,
  size           a positive total K_m is fixed within each size stratum separately.

Both are exact and integer-valued; no floating-point arithmetic enters the tail.

Exhaustive table enumeration is only feasible for small designs: the number of tables is the
product over sizes of C(H_m + m, m), which grows quickly (see `table_count`). For larger
designs use `sampled_tail`, which draws labellings under the same scheme; its answer is a
Monte Carlo estimate of the exact tail, not the exact tail.

The first two moments do not need the enumeration. `exact_moments` returns the exact mean and
variance of C_max under either margin scheme at any histogram, from the joint law of at most
four clusters, so it stays feasible where the exact tail is not.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import comb, prod

import numpy as np

__all__ = [
    "table_count", "enumerate_tables", "contrast", "exact_polynomial",
    "exact_tail", "cmax_from_contrast", "singleton_contrast", "sampled_tail",
    "exact_moments", "size_pattern_count",
]

ENUMERATION_CAP = 2_000_000


# --------------------------------------------------------------------------- counting
def table_count(sizes, scheme="global"):
    """Number of occupancy tables the enumeration would visit, before the K constraint.

    This is the quantity to check before calling `enumerate_tables`: it ignores the
    positive-total constraint, so it is an upper bound on the work.
    """
    h = Counter(int(m) for m in sizes)
    return prod(comb(count + m, m) for m, count in h.items())


def _compositions(total, parts):
    """Every way to write `total` as an ordered sum of `parts` non-negative integers."""
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in _compositions(total - first, parts - 1):
            yield (first,) + rest


def enumerate_tables(sizes, K, scheme="global", size_positives=None):
    """Yield (table, weight) for every admissible occupancy table.

    `table` maps (m, a) -> number of size-m clusters with a positives. `weight` is the exact
    integer count of item-level labellings that produce it: the multinomial choice of which
    clusters take each a, times C(m, a) for each cluster's internal choice.

    scheme="global" fixes only the overall total K. scheme="size" fixes a total per size
    stratum, taken from `size_positives` or, if that is None, from K split as the observed
    data would require (then `size_positives` must be given).
    """
    h = Counter(int(m) for m in sizes)
    if scheme not in ("global", "size"):
        raise ValueError("scheme must be 'global' or 'size'")
    if scheme == "size":
        if size_positives is None:
            raise ValueError("scheme='size' needs size_positives, a {size: positives} mapping")
        if sum(size_positives.values()) != K:
            raise ValueError("size_positives must sum to K")

    order = sorted(h)
    per_size = []
    for m in order:
        rows = []
        target = size_positives[m] if scheme == "size" else None
        for counts in _compositions(h[m], m + 1):
            positives = sum(a * c for a, c in enumerate(counts))
            if target is not None and positives != target:
                continue
            if positives > K:
                continue
            weight = _multinomial(h[m], counts) * prod(
                comb(m, a) ** c for a, c in enumerate(counts) if c)
            rows.append((counts, positives, weight))
        if not rows:
            return
        per_size.append((m, rows))

    for combo in product(*(rows for _, rows in per_size)):
        if sum(positives for _, positives, _ in combo) != K:
            continue
        table = {}
        weight = 1
        for (m, _), (counts, _, w) in zip(per_size, combo):
            weight *= w
            for a, c in enumerate(counts):
                if c:
                    table[(m, a)] = c
        yield table, weight


def _multinomial(total, counts):
    out, left = 1, total
    for c in counts[:-1]:
        out *= comb(left, c)
        left -= c
    return out


# --------------------------------------------------------------------------- the statistic
def contrast(table):
    """D(n) = sum over unordered cluster pairs of |m_s a_r - m_r a_s|, from the table alone.

    Pairs of clusters of the same (m, a) type contribute zero, so only distinct types pair.
    """
    types = sorted(table)
    total = 0
    for i, (m1, a1) in enumerate(types):
        c1 = table[(m1, a1)]
        for (m2, a2) in types[i + 1:]:
            total += c1 * table[(m2, a2)] * abs(m2 * a1 - m1 * a2)
    return total


def cmax_from_contrast(D, N, K):
    """C_max = 1/2 + D / (2 K (N - K)), as an exact Fraction."""
    return Fraction(1, 2) + Fraction(D, 2 * K * (N - K))


def singleton_contrast(table, N, K):
    """The part of D(n) contributed by pairs involving at least one singleton.

    Under exact-size margins this is a constant: see `test_exact_distribution.py`.
    """
    S1 = table.get((1, 1), 0)
    S0 = table.get((1, 0), 0)
    total = S1 * S0                      # singleton-singleton pairs differing in label
    for (m, a), c in table.items():
        if m == 1:
            continue
        total += c * (S1 * (m - a) + S0 * a)
    return total


# --------------------------------------------------------------------------- exact law
def exact_polynomial(sizes, K, scheme="global", size_positives=None, cap=ENUMERATION_CAP):
    """{D: integer weight} over all admissible tables, plus the total weight.

    Raises MemoryError-style ValueError if the design is past `cap` tables; use
    `sampled_tail` there instead.
    """
    budget = table_count(sizes, scheme)
    if budget > cap:
        raise ValueError(
            f"exhaustive enumeration would visit about {budget:.3g} tables, past the cap of "
            f"{cap:.3g}; use sampled_tail for this design")
    weights = Counter()
    for table, w in enumerate_tables(sizes, K, scheme, size_positives):
        weights[contrast(table)] += w
    return dict(weights), sum(weights.values())


def exact_tail(sizes, K, observed_D, scheme="global", size_positives=None,
               cap=ENUMERATION_CAP):
    """Exact upper-tail probability P(D >= observed_D), as a Fraction.

    Ties count against rejection, matching the one-sided convention in the manuscript.
    """
    weights, total = exact_polynomial(sizes, K, scheme, size_positives, cap)
    hit = sum(w for d, w in weights.items() if d >= observed_D)
    return Fraction(hit, total)


# --------------------------------------------------------------------------- exact moments
def _binom(n, k):
    """Binomial coefficient, zero outside its support."""
    return comb(n, k) if 0 <= k <= n else 0


def size_pattern_count(sizes):
    """Number of size multisets the moment calculation can visit: two, three and four clusters.

    With q distinct sizes this is C(q+1, 2) + C(q+2, 3) + C(q+3, 4); patterns that need more
    clusters of one size than the histogram holds are skipped, so this is an upper bound.
    """
    q = len(set(int(m) for m in sizes))
    return comb(q + 1, 2) + comb(q + 2, 3) + comb(q + 3, 4)


def exact_moments(sizes, K, scheme="global", size_positives=None):
    """Exact mean and variance of C_max under a margin scheme, as Fractions.

    Returns {"mean", "variance", "diagonal_variance"}. `diagonal_variance` is the part of the
    variance that comes from the single-edge terms alone, on the same scale as `variance`; the
    difference is the contribution of pairs of distinct edges, which are dependent under
    either scheme.

    scheme="global": the K positives are a uniform K-subset of all items, so the counts of
    any set of clusters are multivariate hypergeometric in (N, K).

    scheme="size": a positive total K_m is fixed inside each size stratum. Strata are then
    independent, and inside the stratum of size m the counts are multivariate hypergeometric
    in (m H_m, K_m). The joint law of a set of clusters is the product over the sizes present.

    Either way E[D_e D_f] involves at most four clusters, and depends on them only through
    their sizes, so the double sum over edges is grouped by size multiset and each multiset is
    evaluated once. All arithmetic is exact.
    """
    h = Counter(int(m) for m in sizes)
    N = sum(int(m) for m in sizes)
    T = K * (N - K)
    if T <= 0:
        raise ValueError("need 0 < K < N")
    if scheme not in ("global", "size"):
        raise ValueError("scheme must be 'global' or 'size'")
    if scheme == "size":
        if size_positives is None:
            raise ValueError("scheme='size' needs size_positives, a {size: positives} mapping")
        if sum(size_positives.values()) != K:
            raise ValueError("size_positives must sum to K")
        stratum_items = {u: u * h[u] for u in h}
        for u in h:
            if not 0 <= size_positives.get(u, 0) <= stratum_items[u]:
                raise ValueError(f"size_positives[{u}] is outside 0..{stratum_items[u]}")
        stratum_total = {u: comb(stratum_items[u], size_positives.get(u, 0)) for u in h}
    else:
        global_total = comb(N, K)

    def probability(shape, x):
        if scheme == "global":
            ways = prod(_binom(m, xi) for m, xi in zip(shape, x))
            ways *= _binom(N - sum(shape), K - sum(x))
            return Fraction(ways, global_total)
        out = Fraction(1)
        for u in set(shape):
            xs = [xi for m, xi in zip(shape, x) if m == u]
            ways = prod(_binom(u, xi) for xi in xs)
            ways *= _binom(stratum_items[u] - u * len(xs), size_positives.get(u, 0) - sum(xs))
            if not ways:
                return Fraction(0)
            out *= Fraction(ways, stratum_total[u])
        return out

    first = Fraction(0)        # E[S], S = sum of edge contrasts
    second = Fraction(0)       # E[S^2]
    diagonal = Fraction(0)     # sum over edges of Var(D_e)
    for clusters in (2, 3, 4):
        for shape in combinations_with_replacement(sorted(h), clusters):
            tuples = prod(comb(h[u], c) for u, c in Counter(shape).items())
            if not tuples:
                continue
            s1 = Fraction(0)
            s2 = Fraction(0)
            for x in product(*(range(m + 1) for m in shape)):
                p = probability(shape, x)
                if not p:
                    continue

                def d(i, j):
                    return abs(shape[j] * x[i] - shape[i] * x[j])

                if clusters == 2:
                    s1 += p * d(0, 1)
                    s2 += p * d(0, 1) ** 2
                elif clusters == 3:
                    s2 += 2 * p * (d(0, 1) * d(0, 2) + d(0, 1) * d(1, 2) + d(0, 2) * d(1, 2))
                else:
                    s2 += 2 * p * (d(0, 1) * d(2, 3) + d(0, 2) * d(1, 3) + d(0, 3) * d(1, 2))
            first += tuples * s1
            second += tuples * s2
            if clusters == 2:
                diagonal += tuples * (s2 - s1 * s1)
    scale = 4 * T * T
    return {
        "mean": Fraction(1, 2) + first / (2 * T),
        "variance": (second - first * first) / scale,
        "diagonal_variance": diagonal / scale,
    }


# --------------------------------------------------------------------------- sampling
def sampled_tail(sizes, K, observed_D, draws=19999, scheme="global",
                 size_positives=None, seed=0):
    """Monte Carlo estimate of the exact tail, by shuffling labels under the same scheme.

    Returns (add-one p-value, mean D, draws). This estimates the quantity `exact_tail`
    computes; it is not that quantity.
    """
    rng = np.random.default_rng(seed)
    sizes = [int(m) for m in sizes]
    N = sum(sizes)
    bounds = np.cumsum([0] + sizes)
    if scheme == "size":
        if size_positives is None:
            raise ValueError("scheme='size' needs size_positives")
        strata = {}
        for idx, m in enumerate(sizes):
            strata.setdefault(m, []).append(idx)

    at_least, running = 0, 0.0
    for _ in range(draws):
        labels = np.zeros(N, dtype=np.int8)
        if scheme == "global":
            labels[rng.choice(N, size=K, replace=False)] = 1
        else:
            for m, idxs in strata.items():
                items = np.concatenate([np.arange(bounds[i], bounds[i + 1]) for i in idxs])
                labels[rng.choice(items, size=size_positives[m], replace=False)] = 1
        counts = np.add.reduceat(labels, bounds[:-1])
        table = Counter(zip(sizes, counts.tolist()))
        D = contrast(dict(table))
        running += D
        if D >= observed_D:
            at_least += 1
    return (at_least + 1) / (draws + 1), running / draws, draws
