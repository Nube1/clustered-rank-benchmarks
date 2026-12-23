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
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod

import numpy as np

__all__ = [
    "table_count", "enumerate_tables", "contrast", "exact_polynomial",
    "exact_tail", "cmax_from_contrast", "singleton_contrast", "sampled_tail",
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
