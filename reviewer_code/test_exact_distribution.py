"""Verification of the exact occupancy-table law in `exact_distribution`.

Every check here is independent of the code it tests: the small cases are compared against
exhaustive enumeration of item-level labellings, and the published null means are recomputed
from the pairwise hypergeometric rather than read from `moment_hist`.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb
import unittest

import numpy as np

from exact_distribution import (
    contrast, cmax_from_contrast, enumerate_tables, exact_moments, exact_polynomial,
    exact_tail, sampled_tail, singleton_contrast, size_pattern_count, table_count,
)

F8_SIZES = [1] * 305 + [2] * 123 + [3] * 55 + [4] * 23 + [5] * 7 + [6] * 2
F9_SIZES = [1] * 86 + [2] * 44 + [3] * 43 + [4] * 13 + [5] * 5 + [6] * 1
F8_K, F9_K = 521, 250
# Positive totals inside each size stratum, from the committed aggregate profile
# (results/extensions.json, size_stratum_counts). They sum to F8_K and F9_K.
F8_SIZE_POSITIVES = {1: 159, 2: 164, 3: 99, 4: 61, 5: 28, 6: 10}
F9_SIZE_POSITIVES = {1: 51, 2: 50, 3: 90, 4: 37, 5: 19, 6: 3}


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


def moments_from_polynomial(weights, total, N, K):
    """Mean and variance of C_max read off an exact law {D: weight}, as Fractions."""
    T = K * (N - K)
    mean = sum(Fraction(w, total) * cmax_from_contrast(d, N, K) for d, w in weights.items())
    var = sum(Fraction(w, total) * (cmax_from_contrast(d, N, K) - mean) ** 2
              for d, w in weights.items())
    return mean, var


class ExactMomentTests(unittest.TestCase):
    """The moment formulas under both margin schemes, and the counts quoted with them."""

    @staticmethod
    def _small_designs():
        for clusters in range(2, 6):
            for sizes in combinations_with_replacement((1, 2, 3), clusters):
                yield list(sizes)
        for clusters in range(2, 4):
            for sizes in combinations_with_replacement((1, 2, 3, 4), clusters):
                if 4 in sizes:
                    yield list(sizes)

    def test_moments_match_enumeration_under_both_margins(self):
        """Mean and variance equal those of the enumerated law, exactly, on every design."""
        checked = {"global": 0, "size": 0}
        for sizes in self._small_designs():
            N = sum(sizes)
            h = Counter(sizes)
            for K in range(1, N):
                weights, total = exact_polynomial(sizes, K)
                want = moments_from_polynomial(weights, total, N, K)
                got = exact_moments(sizes, K)
                self.assertEqual((got["mean"], got["variance"]), want, (sizes, K))
                self.assertGreaterEqual(got["diagonal_variance"], 0)
                checked["global"] += 1
            order = sorted(h)
            for totals in product(*(range(m * h[m] + 1) for m in order)):
                K = sum(totals)
                if not 0 < K < N:
                    continue
                size_positives = dict(zip(order, totals))
                weights, total = exact_polynomial(sizes, K, "size", size_positives)
                want = moments_from_polynomial(weights, total, N, K)
                got = exact_moments(sizes, K, "size", size_positives)
                self.assertEqual((got["mean"], got["variance"]), want, (sizes, size_positives))
                checked["size"] += 1
        # the counts are quoted in the supplement's verification section
        self.assertEqual(checked, {"global": 464, "size": 1471}, checked)

    def test_published_moments_under_both_margins(self):
        """Exact mean and SD at the two reported histograms, global and exact-size."""
        cases = (
            (F8_SIZES, F8_K, None, "0.9380862199", "0.00606943"),
            (F9_SIZES, F9_K, None, "0.9053867300", "0.01196082"),
            (F8_SIZES, F8_K, F8_SIZE_POSITIVES, "0.9459739996", "0.00514673"),
            (F9_SIZES, F9_K, F9_SIZE_POSITIVES, "0.9111117247", "0.01094833"),
        )
        for sizes, K, size_positives, mean, sd in cases:
            if size_positives is None:
                got = exact_moments(sizes, K)
            else:
                self.assertEqual(sum(size_positives.values()), K)
                got = exact_moments(sizes, K, "size", size_positives)
            self.assertEqual(f"{float(got['mean']):.10f}", mean)
            self.assertEqual(f"{float(got['variance']) ** 0.5:.8f}", sd)

    def test_global_mean_agrees_with_the_independent_routine(self):
        """`exact_moments` and the pairwise recomputation give the same Fraction."""
        for sizes, K in ((F8_SIZES, F8_K), (F9_SIZES, F9_K)):
            self.assertEqual(exact_moments(sizes, K)["mean"], null_mean_from_histogram(sizes, K))

    def test_single_edge_variances_are_a_small_share(self):
        """Pairs of distinct edges carry almost all of the variance under the global margin."""
        for sizes, K, share in ((F8_SIZES, F8_K, "0.030"), (F9_SIZES, F9_K, "0.048")):
            got = exact_moments(sizes, K)
            self.assertEqual(f"{float(got['diagonal_variance'] / got['variance']):.3f}", share)

    def test_exact_size_moments_agree_with_sampling(self):
        """A size-stratified shuffle estimates the same mean, within simulation error."""
        sizes = [1] * 6 + [2] * 5 + [3] * 3
        size_positives = {1: 2, 2: 6, 3: 4}
        K, N = sum(size_positives.values()), sum(sizes)
        got = exact_moments(sizes, K, "size", size_positives)
        _, mean_D, draws = sampled_tail(sizes, K, 0, draws=4000, scheme="size",
                                        size_positives=size_positives, seed=11)
        mc = float(cmax_from_contrast(0, N, K)) + mean_D / (2 * K * (N - K))
        se = (float(got["variance"]) / draws) ** 0.5
        self.assertLess(abs(mc - float(got["mean"])), 4 * se)

    def test_counts_quoted_in_the_supplement(self):
        """Table counts, edge-pair counts and size-pattern counts at the two histograms."""
        self.assertEqual(f"{table_count(F8_SIZES):.2e}", "2.85e+19")
        self.assertEqual(f"{table_count(F9_SIZES):.2e}", "5.74e+15")
        self.assertEqual(f"{comb(len(F8_SIZES), 2) ** 2:.2e}", "1.75e+10")
        self.assertEqual(f"{comb(len(F9_SIZES), 2) ** 2:.2e}", "3.36e+08")
        self.assertEqual(size_pattern_count(F8_SIZES), 21 + 56 + 126)

    def test_exact_size_null_equals_size_specific_prevalence_null(self):
        """Independent labels with a prevalence per size, given every stratum total, are
        uniform inside each stratum: the model-based form of the exact-size null."""
        sizes = [1, 1, 2, 3]
        stratum = [m for m in sizes for _ in range(m)]          # the size stratum of each item
        prevalence = {1: 0.2, 2: 0.7, 3: 0.45}
        groups = {}
        for labels in product((0, 1), repeat=len(stratum)):
            mass = 1.0
            totals = Counter()
            for y, m in zip(labels, stratum):
                mass *= prevalence[m] if y else 1 - prevalence[m]
                totals[m] += y
            groups.setdefault(tuple(totals[m] for m in sorted(prevalence)), []).append(mass)
        for totals, masses in groups.items():
            self.assertAlmostEqual(max(masses), min(masses), places=15, msg=totals)
            expected = prod_comb(Counter(stratum), totals)
            self.assertEqual(len(masses), expected, totals)

    def test_printed_profiles_reproduce_the_observed_maximum(self):
        """The size-by-count tables are read from the supplement's LaTeX source. Each row
        must be internally consistent, the tables must equal the committed profiles, and
        they must give the observed contrast, maximum, mixed count and within-pair count."""
        import json
        from pathlib import Path
        import re
        source = (Path(__file__).resolve().parents[1] / "paper" /
                  "notation_section.tex").read_text()
        body = source[source.index("F8 & 1 &"):]
        body = body[:body.index("\\bottomrule")]
        printed, gene = {}, None
        for line in body.splitlines():
            if "&" not in line:
                continue
            cells = [c.strip() for c in line.rstrip("\\").split("&")]
            self.assertEqual(len(cells), 11, line)        # gene, m, a = 0..6, H_m, K_m
            gene = cells[0] or gene
            m = int(cells[1])
            counts = [int(c) for c in cells[2:9] if c != "$\\cdot$"]
            self.assertEqual(len(counts), m + 1, line)     # a dot exactly where a > m
            self.assertEqual(sum(counts), int(cells[9]), line)                       # H_m
            self.assertEqual(sum(a * c for a, c in enumerate(counts)), int(cells[10]), line)
            printed.setdefault(gene, {})[m] = counts
        self.assertEqual(sorted(printed), ["F8", "F9"])
        self.assertEqual(printed["F9"][6], [0, 0, 0, 1, 0, 0, 0])   # one residue, three severe
        want = {"F8": (157283, "0.951926", 110, 221, F8_SIZE_POSITIVES),
                "F9": (28126, "0.913618", 61, 136, F9_SIZE_POSITIVES)}
        committed = json.loads((Path(__file__).resolve().parent / "results" /
                                "extensions.json").read_text())["cohorts"]
        for gene, rows in printed.items():
            table = {(m, a): c for m, counts in rows.items() for a, c in enumerate(counts) if c}
            profile = {(r["size"], r["positives"]): r["count"] for r in committed[gene]["profile"]}
            self.assertEqual(table, profile, gene)
            N, K = committed[gene]["N"], committed[gene]["K"]
            D, cmax, mixed, W, size_positives = want[gene]
            self.assertEqual(contrast(table), D)
            self.assertEqual(f"{float(cmax_from_contrast(D, N, K)):.6f}", cmax)
            self.assertEqual(sum(c for (m, a), c in table.items() if 0 < a < m), mixed)
            self.assertEqual(sum(c * a * (m - a) for (m, a), c in table.items()), W)
            self.assertEqual({m: sum(a * c for a, c in enumerate(counts))
                              for m, counts in rows.items()}, size_positives)


def prod_comb(items_per_stratum, totals):
    out = 1
    for m, k in zip(sorted(items_per_stratum), totals):
        out *= comb(items_per_stratum[m], k)
    return out


if __name__ == "__main__":
    unittest.main(verbosity=2)
