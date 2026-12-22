import itertools
import math
import unittest
from fractions import Fraction

from purepriv.core import (
    all_partitions, balanced_partitions, block_partitions, bucket_supports,
    cut_size, edge_neighbours, expected_value, flip_edge, graph_from_edges,
    k_supports, max_log_ratio, mechanism_probs, node_neighbours,
    overlap_advantage, partition_mechanism, planted_sbm, random_graph,
    support_overlap, support_scores, truncated_delta,
)


class TestPartitions(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(len(all_partitions(8)), 128)
        self.assertEqual(len(balanced_partitions(12)), 462)
        self.assertEqual(len(balanced_partitions(8)), 35)

    def test_cut_by_hand(self):
        # path 0-1-2-3, B={1,3}: edges 0-1,1-2,2-3 all cross
        adj = graph_from_edges(4, [(0, 1), (1, 2), (2, 3)])
        self.assertEqual(cut_size(adj, 0b1010), 3)
        self.assertEqual(cut_size(adj, 0), 0)
        # triangle 0,1,2 plus isolated 3; B={1}: cut 2
        adj = graph_from_edges(4, [(0, 1), (1, 2), (0, 2)])
        self.assertEqual(cut_size(adj, 0b0010), 2)

    def test_block_partitions_count_and_validation(self):
        blocks = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)]
        self.assertEqual(len(block_partitions(12, blocks)), 8)
        with self.assertRaises(ValueError):
            block_partitions(4, [(0, 1), (2,)])

    def test_overlap_advantage(self):
        planted = sum(1 << v for v in range(6, 12))
        self.assertEqual(overlap_advantage(planted, planted, 12), 1)
        self.assertEqual(overlap_advantage(0, planted, 12), 0)


class TestMechanism(unittest.TestCase):
    def test_probs_exact_and_sum_one(self):
        probs = mechanism_probs([0, 1, 2], Fraction(2))
        self.assertEqual(probs, [Fraction(1, 7), Fraction(2, 7),
                                 Fraction(4, 7)])
        self.assertEqual(sum(probs), 1)

    def test_alpha_one_is_uniform(self):
        probs = mechanism_probs([5, -3, 100], Fraction(1))
        self.assertEqual(probs, [Fraction(1, 3)] * 3)

    def test_expected_value_exact(self):
        probs = mechanism_probs([0, 1], Fraction(3))
        self.assertEqual(expected_value(probs, [0, 10]), Fraction(15, 2))

    def test_score_sensitivity_edge_flip_at_most_one(self):
        adj = random_graph(9, 0.5, 7)
        for a, b in itertools.combinations(range(9), 2):
            nb = flip_edge(adj, a, b)
            for mask in all_partitions(9):
                self.assertLessEqual(
                    abs(cut_size(adj, mask) - cut_size(nb, mask)), 1)

    def test_internal_score_needs_balance(self):
        # unconstrained internal score is maximised by trivial partition
        adj = planted_sbm(12, 0.9, 0.1, 3)
        _, scores, _ = partition_mechanism(adj, Fraction(2), score="internal")
        self.assertEqual(scores[0], max(scores))  # mask 0 = all in A
        cands = balanced_partitions(12)
        _, bscores, _ = partition_mechanism(adj, Fraction(2), cands,
                                            score="internal")
        self.assertLess(max(bscores), max(scores))


class TestPrivacyAudit(unittest.TestCase):
    def test_edge_adjacency_pure_dp_bound(self):
        adj = planted_sbm(8, 0.8, 0.2, 1)
        for alpha in (Fraction(5, 4), Fraction(3, 2), Fraction(2)):
            log_ratio, ratio = max_log_ratio(adj, alpha, edge_neighbours(adj))
            self.assertLessEqual(ratio, alpha ** 2)  # epsilon = 2 ln alpha
            self.assertLessEqual(log_ratio, 2 * math.log(float(alpha)) + 1e-12)
            self.assertGreater(ratio, 1)  # mechanism is not constant

    def test_balanced_internal_also_pure(self):
        adj = planted_sbm(8, 0.8, 0.2, 1)
        alpha = Fraction(3, 2)
        _, ratio = max_log_ratio(adj, alpha, edge_neighbours(adj),
                                 balanced_partitions(8), score="internal")
        self.assertLessEqual(ratio, alpha ** 2)

    def test_node_adjacency_breaks_edge_epsilon(self):
        adj = planted_sbm(8, 0.8, 0.2, 1)
        alpha = Fraction(3, 2)
        worst = max(max_log_ratio(adj, alpha, node_neighbours(adj, v),
                                  balanced_partitions(8),
                                  score="internal")[1] for v in range(8))
        self.assertGreater(worst, alpha ** 2)  # true loss > edge epsilon

    def test_truncation_has_positive_delta(self):
        adj = planted_sbm(8, 0.8, 0.2, 1)
        delta, _ = truncated_delta(adj, Fraction(3, 2), 8, score="internal")
        self.assertGreater(delta, 0)
        # full support truncation = no truncation, delta exactly 0
        delta_full, _ = truncated_delta(adj, Fraction(3, 2), 128)
        self.assertEqual(delta_full, 0)


class TestSketch(unittest.TestCase):
    def test_aligned_sketch_contains_planted(self):
        blocks = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)]
        planted = sum(1 << v for v in range(6, 12))
        self.assertIn(planted, block_partitions(12, blocks))

    def test_misaligned_pairs_force_zero_advantage(self):
        blocks = [(0, 6), (1, 7), (2, 8), (3, 9), (4, 10), (5, 11)]
        planted = sum(1 << v for v in range(6, 12))
        balanced = [m for m in block_partitions(12, blocks)
                    if bin(m).count("1") == 6]
        self.assertTrue(balanced)
        for mask in balanced:
            self.assertEqual(overlap_advantage(mask, planted, 12), 0)

    def test_sketch_same_epsilon_bound(self):
        adj = planted_sbm(12, 0.8, 0.2, 0)
        blocks = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)]
        cand = [m for m in block_partitions(12, blocks)
                if bin(m).count("1") == 6]
        alpha = Fraction(3, 2)
        _, ratio = max_log_ratio(adj, alpha, edge_neighbours(adj), cand,
                                 score="internal")
        self.assertLessEqual(ratio, alpha ** 2)


class TestSparse(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(len(k_supports(12, 3)), 220)
        self.assertEqual(len(bucket_supports(12, 3, 1)), 4)
        self.assertEqual(len(bucket_supports(12, 2, 2)), 15)

    def test_support_score_sensitivity(self):
        counts = [5, 1, 9, 0]
        supports = k_supports(4, 2)
        base = support_scores(counts, supports)
        moved = [4, 2, 9, 0]  # one voter moves 0 -> 1
        after = support_scores(moved, supports)
        for x, y in zip(base, after):
            self.assertLessEqual(abs(x - y), 1)

    def test_overlap(self):
        self.assertEqual(support_overlap({1, 5, 9}, {1, 5, 9}), 1)
        self.assertEqual(support_overlap({0, 2, 4}, {1, 5, 9}), 0)


class TestUtilityDirection(unittest.TestCase):
    def test_more_alpha_less_regret_maxcut(self):
        regrets = []
        for alpha in (Fraction(1), Fraction(3, 2), Fraction(4)):
            total = Fraction(0)
            for seed in range(10):
                adj = random_graph(10, 0.5, seed)
                _, scores, probs = partition_mechanism(adj, alpha)
                total += max(scores) - expected_value(probs, scores)
            regrets.append(total)
        self.assertGreater(regrets[0], regrets[1])
        self.assertGreater(regrets[1], regrets[2])

    def test_stronger_signal_better_recovery(self):
        planted = sum(1 << v for v in range(6, 12))
        bal = balanced_partitions(12)
        advs = []
        for p_in, p_out in ((0.55, 0.45), (0.9, 0.1)):
            total = Fraction(0)
            for seed in range(15):
                adj = planted_sbm(12, p_in, p_out, 100 + seed)
                cands, _, probs = partition_mechanism(
                    adj, Fraction(3, 2), bal, score="internal")
                total += expected_value(
                    probs, [overlap_advantage(m, planted, 12) for m in cands])
            advs.append(total)
        self.assertGreater(advs[1], advs[0])


if __name__ == "__main__":
    unittest.main()
