"""Verification of the exact occupancy-table law in `exact_distribution`.

Every check here is independent of the code it tests: the small cases are compared against
exhaustive enumeration of item-level labellings, and the published null means are recomputed
from the pairwise hypergeometric rather than read from `moment_hist`.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb
import unittest

import numpy as np

from exact_distribution import (
    contrast, cmax_from_contrast, enumerate_tables, exact_polynomial, exact_tail,
    sampled_tail, singleton_contrast, table_count,
)

F8_SIZES = [1] * 305 + [2] * 123 + [3] * 55 + [4] * 23 + [5] * 7 + [6] * 2
F9_SIZES = [1] * 86 + [2] * 44 + [3] * 43 + [4] * 13 + [5] * 5 + [6] * 1
F8_K, F9_K = 521, 250


# ------------------------------------------------------------------ reference implementations
def brute_polynomial(sizes, K):
    """Exact law by enumerating every item-level labelling, with no table algebra."""
    N = sum(sizes)
    bounds = np.cumsum([0] + list(sizes))
    weights = Counter()
    for positives in combinations(range(N), K):
        chosen = set(positives)
        counts = [sum(1 for i in range(bounds[r], bounds[r + 1]) if i in chosen)
                  for r in range(len(sizes))]
        D = 0
        for r, s in combinations(range(len(sizes)), 2):
            D += abs(sizes[s] * counts[r] - sizes[r] * counts[s])
        weights[D] += 1
    return dict(weights)


def brute_polynomial_size(sizes, size_positives):
    """The same, restricted to labellings with a fixed positive total in each size stratum."""
    N = sum(sizes)
    bounds = np.cumsum([0] + list(sizes))
    K = sum(size_positives.values())
    weights = Counter()
    for positives in combinations(range(N), K):
        chosen = set(positives)
        counts = [sum(1 for i in range(bounds[r], bounds[r + 1]) if i in chosen)
                  for r in range(len(sizes))]
        per_size = Counter()
        for m, a in zip(sizes, counts):
            per_size[m] += a
        if any(per_size[m] != t for m, t in size_positives.items()):
            continue
        D = 0
        for r, s in combinations(range(len(sizes)), 2):
            D += abs(sizes[s] * counts[r] - sizes[r] * counts[s])
        weights[D] += 1
    return dict(weights)


def pair_expectation(u, v, N, K):
    """E|v A_u - u A_v| for two clusters of sizes u and v under the global margin."""
    total = Fraction(0)
    denom = comb(N, K)
    for x in range(min(u, K) + 1):
        for z in range(min(v, K - x) + 1):
            rest = comb(N - u - v, K - x - z)
            if not rest:
                continue
            total += Fraction(abs(v * x - u * z) * comb(u, x) * comb(v, z) * rest, denom)
    return total


def null_mean_from_histogram(sizes, K):
    """Exact E[C_max], recomputed from the pairwise hypergeometric and size-pair counts."""
    h = Counter(int(m) for m in sizes)
    N, T = sum(sizes), K * (sum(sizes) - K)
    total = Fraction(0)
    for u, v in combinations_with_replacement(sorted(h), 2):
        pairs = h[u] * h[v] if u != v else comb(h[u], 2)
        if not pairs:
            continue
        total += pairs * pair_expectation(u, v, N, K)
    return Fraction(1, 2) + total / (2 * T)


# ------------------------------------------------------------------------------- tests
class ExactDistributionTests(unittest.TestCase):

    def test_worked_polynomials(self):
        """The handover's worked example, under both margin schemes."""
        weights, total = exact_polynomial([1, 2, 2], 2, scheme="global")
        self.assertEqual(total, 10)
        self.assertEqual(weights, {2: 4, 5: 4, 6: 2})

        weights, total = exact_polynomial(
            [1, 2, 2], 2, scheme="size", size_positives={1: 0, 2: 2})
        self.assertEqual(total, 6)
        self.assertEqual(weights, {2: 4, 6: 2})

    def test_against_exhaustive_global(self):
        """Table algebra must match item-level enumeration, global margin."""
        cases = 0
        for sizes in self._small_designs():
            N = sum(sizes)
            for K in range(1, N):
                if comb(N, K) > 200000:
                    continue
                want = brute_polynomial(sizes, K)
                got, total = exact_polynomial(sizes, K, scheme="global")
                self.assertEqual(got, want, (sizes, K))
                self.assertEqual(total, comb(N, K), (sizes, K))
                cases += 1
        self.assertGreaterEqual(cases, 190)
        print(f"    global margin: {cases} designs matched exhaustive enumeration")

    def test_against_exhaustive_size_conditioned(self):
        """The same, with a positive total fixed inside each size stratum."""
        cases = 0
        for sizes in self._small_designs():
            N = sum(sizes)
            h = Counter(sizes)
            caps = {m: m * c for m, c in h.items()}
            for totals in self._strata_totals(caps):
                K = sum(totals.values())
                if K == 0 or K == N or comb(N, K) > 200000:
                    continue
                want = brute_polynomial_size(sizes, totals)
                if not want:
                    continue
                got, _ = exact_polynomial(sizes, K, scheme="size", size_positives=totals)
                self.assertEqual(got, want, (sizes, totals))
                cases += 1
        self.assertGreaterEqual(cases, 640)
        print(f"    size-conditioned margin: {cases} designs matched exhaustive enumeration")

    def test_published_null_means(self):
        """Theorem 1's means at the two reported histograms, to ten decimal places."""
        for sizes, K, want in ((F8_SIZES, F8_K, "0.9380862199"),
                               (F9_SIZES, F9_K, "0.9053867300")):
            mu = null_mean_from_histogram(sizes, K)
            self.assertEqual(f"{float(mu):.10f}", want, (len(sizes), K, float(mu)))

    def test_singleton_contribution_is_constant_under_size_margins(self):
        """S2-S3: the singleton part of D is fixed once each size stratum's total is fixed."""
        for sizes, totals in (([1, 1, 2, 3], {1: 1, 2: 1, 3: 2}),
                              ([1, 1, 1, 2, 2, 4], {1: 2, 2: 2, 4: 1}),
                              ([1, 2, 2, 3, 3], {1: 1, 2: 2, 3: 3})):
            N, K = sum(sizes), sum(totals.values())
            seen = {singleton_contrast(t, N, K)
                    for t, _ in enumerate_tables(sizes, K, "size", totals)}
            self.assertEqual(len(seen), 1, (sizes, totals, seen))

        # ...and it is not constant under the global margin, or the result would be vacuous.
        seen = {singleton_contrast(t, 7, 3)
                for t, _ in enumerate_tables([1, 1, 2, 3], 3, "global")}
        self.assertGreater(len(seen), 1)

    def test_nonsingleton_test_is_equivalent_under_size_margins(self):
        """The constant shift means the full and nonsingleton-only tails agree exactly."""
        sizes, totals = [1, 1, 1, 2, 2, 3], {1: 2, 2: 2, 3: 1}
        K = sum(totals.values())
        full = [(contrast(t), w) for t, w in enumerate_tables(sizes, K, "size", totals)]
        shift = {singleton_contrast(t, sum(sizes), K)
                 for t, _ in enumerate_tables(sizes, K, "size", totals)}.pop()
        inner = [(D - shift, w) for D, w in full]

        sub = [m for m in sizes if m > 1]
        sub_totals = {m: t for m, t in totals.items() if m > 1}
        sub_K = sum(sub_totals.values())
        want = Counter()
        for t, w in enumerate_tables(sub, sub_K, "size", sub_totals):
            want[contrast(t)] += w
        got = Counter()
        for D, w in inner:
            got[D] += w
        # The singleton labellings are a constant multiplicity, so the laws agree exactly
        # as probabilities even though the integer weights differ by that factor.
        gt, wt = sum(got.values()), sum(want.values())
        self.assertEqual({d: Fraction(w, gt) for d, w in got.items()},
                         {d: Fraction(w, wt) for d, w in want.items()})
        self.assertEqual(gt % wt, 0)

    def test_all_singletons(self):
        """With every cluster a singleton the statistic is constant and the tail is one."""
        for R in (3, 5, 8):
            sizes = [1] * R
            for K in range(1, R):
                weights, total = exact_polynomial(sizes, K, scheme="global")
                self.assertEqual(len(weights), 1, (R, K))
                D = next(iter(weights))
                self.assertEqual(D, K * (R - K))
                self.assertEqual(cmax_from_contrast(D, R, K), 1)
                self.assertEqual(exact_tail(sizes, K, D, scheme="global"), 1)

    def test_tail_convention_and_sampling(self):
        """Ties count against rejection, and the sampler tracks the exact tail."""
        sizes, K = [1, 2, 2, 3], 4
        weights, total = exact_polynomial(sizes, K, scheme="global")
        D0 = sorted(weights)[len(weights) // 2]
        exact = exact_tail(sizes, K, D0, scheme="global")
        self.assertEqual(exact, Fraction(sum(w for d, w in weights.items() if d >= D0), total))
        p, mean_D, draws = sampled_tail(sizes, K, D0, draws=20000, seed=11)
        self.assertLess(abs(p - float(exact)), 0.02, (p, float(exact)))

    def test_enumeration_cap_is_reported_not_silently_approximated(self):
        self.assertGreater(table_count(F8_SIZES), 1e18)
        with self.assertRaises(ValueError):
            exact_polynomial(F8_SIZES, F8_K, scheme="global")

    # ------------------------------------------------------------------ helpers
    @staticmethod
    def _small_designs():
        designs = []
        for R in (3, 4, 5):
            for combo in combinations_with_replacement((1, 2, 3, 4), R):
                if 6 <= sum(combo) <= 13:
                    designs.append(list(combo))
        designs += [[1, 1, 2, 4], [2, 2, 3, 3], [3, 3, 3], [1, 2, 3, 4], [2, 3, 4],
                    [1, 1, 1, 2, 2, 2], [1, 1, 2, 2, 3], [5, 5], [1, 5, 6]]
        return designs

    @staticmethod
    def _strata_totals(caps):
        keys = sorted(caps)
        def walk(i, acc):
            if i == len(keys):
                yield dict(acc)
                return
            for t in range(caps[keys[i]] + 1):
                acc[keys[i]] = t
                yield from walk(i + 1, acc)
        yield from walk(0, {})




class CritiqueResponseTests(unittest.TestCase):
    """Claims added in v1.8.0 in response to the supplement critique."""

    def test_simple_bound_not_attained_with_two_mixed_clusters(self):
        """The 'at most one mixed cluster' characterisation holds even at equal proportions.

        A critique proposed equal-proportion mixed clusters as a counterexample. It is
        not one: equal proportions make the pair's orientation immaterial, not its
        forfeited credit zero.
        """
        from fractions import Fraction as F
        from itertools import combinations
        for counts in ([(1, 1), (1, 1)], [(2, 2), (1, 1)], [(1, 1), (2, 2), (3, 3)],
                       [(1, 2), (2, 4)], [(3, 1), (6, 2)]):
            a = [c[0] for c in counts]
            b = [c[1] for c in counts]
            m = [x + y for x, y in zip(a, b)]
            N, K = sum(m), sum(a)
            T = K * (N - K)
            D = sum(abs(m[s] * a[r] - m[r] * a[s]) for r, s in combinations(range(len(a)), 2))
            cmax = F(1, 2) + F(D, 2 * T)
            bound = 1 - F(sum(x * y for x, y in zip(a, b)), 2 * T)
            deficit = sum(min(a[r] * b[s], a[s] * b[r])
                          for r, s in combinations(range(len(a)), 2))
            self.assertEqual(bound - cmax, F(deficit, T), counts)
            self.assertLess(cmax, bound, counts)          # never attained: two or more mixed
        # and with one mixed cluster it IS attained
        a, b = [1, 2, 0], [1, 0, 3]
        m = [x + y for x, y in zip(a, b)]
        N, K = sum(m), sum(a)
        T = K * (N - K)
        D = sum(abs(m[s] * a[r] - m[r] * a[s]) for r, s in combinations(range(3), 2))
        self.assertEqual(F(1, 2) + F(D, 2 * T),
                         1 - F(sum(x * y for x, y in zip(a, b)), 2 * T))

    def test_bivariate_exponent_is_an_integer(self):
        """lcm of the DOUBLED pair weights is what makes the y exponent integral."""
        import math
        for w in ([1, 1], [1, 2, 3], [2, 3, 4], [1, 4, 6]):
            lam = math.lcm(*[2 * x for x in w])
            for x in w:
                self.assertEqual(lam % (2 * x), 0, (w, x))
        # the failing case for the naive choice: a tied 1-vs-1 cluster has 2U = 1
        w = [1]
        self.assertNotEqual((math.lcm(*w) * 1) % 2, 0)   # lcm{w} * U = 1/2, not an integer

    def test_count_dispersion_identity(self):
        """Var(a | m) = m pbar (1-pbar) + m(m-1) Var(p), linking the excess to Prop 7."""
        rng = np.random.default_rng(5)
        for m, law in ((3, [0.2, 0.8]), (4, [0.5]), (5, [0.1, 0.4, 0.9])):
            p = np.array(law)
            draws = rng.choice(p, size=300000)
            a = rng.binomial(m, draws)
            predicted = m * p.mean() * (1 - p.mean()) + m * (m - 1) * p.var()
            self.assertLess(abs(a.var() - predicted) / predicted, 0.02, (m, law))

    def test_randomisation_null_equals_constant_prevalence_null(self):
        """iid Bernoulli(p) labels conditioned on the total are uniform, for every p."""
        from math import comb
        from itertools import combinations
        N, K = 6, 3
        for p in (0.2, 0.5, 0.9):
            # exact, not simulated: every K-subset has the same unconditional mass
            masses = {s: p ** K * (1 - p) ** (N - K) for s in combinations(range(N), K)}
            total = sum(masses.values())
            for s, v in masses.items():
                self.assertAlmostEqual(v / total, 1 / comb(N, K), places=12)

    def test_gaussian_conditional_covariance_structure(self):
        """Residual covariances behind the orthant correlations (1-c)/(2-c) and -c/(2-c)."""
        rng = np.random.default_rng(17)
        for q, n1, n0 in ((1, 60, 60), (2, 50, 40)):
            c = 1 / n1 + 1 / n0
            reps = 40000
            R1 = np.empty((reps, q)); R2 = np.empty((reps, q)); R3 = np.empty((reps, q))
            for t in range(reps):
                X1 = rng.standard_normal((n1, q)); X0 = rng.standard_normal((n0, q))
                d = X1.mean(0) - X0.mean(0)
                R1[t] = X1[0] - X0[0] - d        # reference pair
                R2[t] = X1[0] - X0[1] - d        # shares the positive
                R3[t] = X1[1] - X0[1] - d        # disjoint from the reference
            self.assertLess(abs(R1.var() - (2 - c)), 0.05, (q, n1, n0))
            self.assertLess(abs((R1 * R2).mean() - (1 - c)), 0.05, (q, n1, n0))
            self.assertLess(abs((R3 * R1).mean() + c), 0.05, (q, n1, n0))

    def test_training_pair_classes_partition(self):
        """T + T(n1+n0-2) + T(n1-1)(n0-1) = T^2 for every design."""
        for n1, n0 in ((5, 4), (250, 136), (200, 200), (1, 7)):
            T = n1 * n0
            self.assertEqual(T + T * (n1 + n0 - 2) + T * (n1 - 1) * (n0 - 1), T * T)



class JointWithinClusterTests(unittest.TestCase):
    """The worked covariance of the two within-cluster statistics (v1.8.3).

    The supplement's number depends on the tie pattern as well as on the class
    counts, so both configurations are pinned here.
    """

    @staticmethod
    def _h(u, v):
        return Fraction(1) if u > v else (Fraction(1, 2) if u == v else Fraction(0))

    @classmethod
    def _cluster_law(cls, scores, a):
        from itertools import combinations as comb_
        m = len(scores)
        w = a * (m - a)
        law = Counter()
        for I in comb_(range(m), a):
            P = set(I)
            V = sum(2 * cls._h(scores[i], scores[j])
                    for i in P for j in range(m) if j not in P)
            law[Fraction(V, 2 * w)] += 1
        return law, w

    @classmethod
    def _cov(cls, clusters):
        from itertools import product as prod_
        laws = [cls._cluster_law(s, a) for s, a in clusters]
        W = sum(w for _, w in laws)
        M = len(laws)
        joint = Counter()
        for combo in prod_(*[list(l.items()) for l, _ in laws]):
            mult, star, eq = 1, Fraction(0), Fraction(0)
            for (A, c), (_, w) in zip(combo, laws):
                mult *= c
                star += w * A
                eq += A
            joint[(star / W, eq / M)] += mult
        tot = sum(joint.values())
        ex = sum(k[0] * v for k, v in joint.items()) / tot
        ey = sum(k[1] * v for k, v in joint.items()) / tot
        exy = sum(k[0] * k[1] * v for k, v in joint.items()) / tot
        return tot, ex, ey, exy - ex * ey

    def test_distinct_scores_configuration(self):
        """Sizes (2,3,3), a=(1,1,2), no ties: marginals 1/2, covariance 11/180."""
        cfg = [([3.0, 1.0], 1), ([3.0, 2.0, 1.0], 1), ([3.0, 2.0, 1.0], 2)]
        tot, ex, ey, cov = self._cov(cfg)
        self.assertEqual(tot, 18)
        self.assertEqual(ex, Fraction(1, 2))
        self.assertEqual(ey, Fraction(1, 2))
        self.assertEqual(cov, Fraction(11, 180))

    def test_tied_scores_configuration(self):
        """The same counts with one tied pair in each size-three cluster: 1/20."""
        cfg = [([3.0, 1.0], 1), ([2.0, 2.0, 1.0], 1), ([5.0, 4.0, 4.0], 2)]
        tot, ex, ey, cov = self._cov(cfg)
        self.assertEqual(tot, 18)
        self.assertEqual(ex, Fraction(1, 2))
        self.assertEqual(ey, Fraction(1, 2))
        self.assertEqual(cov, Fraction(1, 20))

    def test_dependence_is_configuration_independent(self):
        """Whatever the tie pattern, the two statistics are not uncorrelated."""
        for cfg in ([([3.0, 1.0], 1), ([3.0, 2.0, 1.0], 1), ([3.0, 2.0, 1.0], 2)],
                    [([3.0, 1.0], 1), ([2.0, 2.0, 1.0], 1), ([5.0, 4.0, 4.0], 2)],
                    [([4.0, 1.0], 1), ([9.0, 5.0, 2.0], 2), ([7.0, 7.0, 3.0, 1.0], 2)]):
            _, ex, ey, cov = self._cov(cfg)
            self.assertEqual(ex, Fraction(1, 2))
            self.assertEqual(ey, Fraction(1, 2))
            self.assertNotEqual(cov, 0)

if __name__ == "__main__":
    unittest.main(verbosity=2)
