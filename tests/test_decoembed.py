import unittest
from fractions import Fraction as F
from itertools import combinations, product

from decoembed_lab import (
    all_assignments, approx_energy, approx_error, block_coordinate_refine,
    can_embed, cut_mass, embedding_valid, energy, error_range, gap_bound,
    greedy_block, greedy_partition, hardware_graph, local_flip_refine,
    min_qubits, optimal_block, retained_mass, retained_of_subset,
    solve_exact, total_mass, warm_gap, warm_start,
)
from decoembed_lab import _chains


class TestCenteredError(unittest.TestCase):
    def test_single_edge_errors(self):
        drop = [approx_error([0, 0], {(0, 1): F(2)}, x, [(0,), (1,)],
                             "drop") for x in all_assignments(2)]
        cent = [approx_error([0, 0], {(0, 1): F(2)}, x, [(0,), (1,)],
                             "centered") for x in all_assignments(2)]
        self.assertEqual(drop, [F(0), F(0), F(0), F(2)])
        self.assertEqual(cent, [F(0), F(-1), F(-1), F(0)])

    def test_centered_error_formula(self):
        # e = -J/2 * [x_i != x_j] for a single cut edge, any sign of J
        for J in (F(3), F(-5, 2)):
            for x in all_assignments(2):
                e = approx_error([0, 0], {(0, 1): J}, x, [(0,), (1,)],
                                 "centered")
                self.assertEqual(e, -J / 2 if x[0] != x[1] else F(0))

    def test_error_depends_only_on_cut(self):
        h = [F(1), F(-2), F(3)]
        J = {(0, 1): F(2), (1, 2): F(-1), (0, 2): F(5)}
        part = [(0, 1), (2,)]
        for x in all_assignments(3):
            self.assertEqual(
                approx_error(h, J, x, part, "centered"),
                approx_error([0, 0, 0],
                             {(0, 2): F(5), (1, 2): F(-1)}, x, part,
                             "centered"))

    def test_gap_bound_halved_and_valid(self):
        edges = list(combinations(range(4), 2))
        part = [(0, 1), (2, 3)]
        for js in product([-1, 1], repeat=6):
            J = dict(zip(edges, js))
            self.assertEqual(gap_bound(J, part, "centered") * 2,
                             gap_bound(J, part, "drop"))
            for mode in ("drop", "centered"):
                self.assertLessEqual(error_range([0] * 4, J, part, mode),
                                     gap_bound(J, part, mode))
                self.assertLessEqual(warm_gap([0] * 4, J, part, mode),
                                     gap_bound(J, part, mode))

    def test_error_range_distribution(self):
        edges = list(combinations(range(4), 2))
        from collections import Counter
        for mode, expected in (("drop", {F(2): 8, F(3): 32, F(4): 24}),
                               ("centered", {F(1): 32, F(2): 32})):
            dist = Counter()
            for js in product([-1, 1], repeat=6):
                dist[error_range([0] * 4, dict(zip(edges, js)),
                                 [(0, 1), (2, 3)], mode)] += 1
            self.assertEqual(dict(dist), expected)


class TestMassAndGreedy(unittest.TestCase):
    def test_mass_bookkeeping(self):
        h = [F(1)] * 8
        J = {(i, j): (F(4) if i // 4 == j // 4 else F(1, 4))
             for i, j in combinations(range(8), 2)}
        part = [(0, 1, 2, 3), (4, 5, 6, 7)]
        self.assertEqual(total_mass(h, J), F(60))
        self.assertEqual(retained_mass(h, J, part), F(56))
        self.assertEqual(cut_mass(J, part), F(4))

    def test_greedy_optimal_on_clustered(self):
        h = [F(1)] * 8
        J = {(i, j): (F(4) if i // 4 == j // 4 else F(1, 4))
             for i, j in combinations(range(8), 2)}
        for k in range(2, 7):
            opt = optimal_block(h, J, k)[0]
            for seed in range(8):
                self.assertEqual(
                    retained_of_subset(h, J, greedy_block(h, J, seed, k)),
                    opt)

    def test_greedy_trap(self):
        h = [F(0)] * 5
        J = {(0, 1): F(10), (0, 2): F(9), (2, 3): F(9), (2, 4): F(9),
             (3, 4): F(9)}
        self.assertEqual(optimal_block(h, J, 3), (F(27), (2, 3, 4)))
        self.assertEqual(greedy_block(h, J, 0, 3), (0, 1, 2))
        self.assertEqual(retained_of_subset(h, J, (0, 1, 2)), F(19))

    def test_greedy_partition_recovers_clusters(self):
        h = [F(-1)] * 8
        J = {(i, j): (F(4) if i // 4 == j // 4 else F(-1, 4))
             for i, j in combinations(range(8), 2)}
        self.assertEqual(greedy_partition(h, J, 4),
                         [(0, 1, 2, 3), (4, 5, 6, 7)])
        self.assertEqual(warm_gap(h, J, greedy_partition(h, J, 4),
                                  "centered"), F(0))


class TestWarmStart(unittest.TestCase):
    def test_singleton_centered_vs_drop(self):
        h = [F(-1)] * 8
        J = {(i, j): (F(4) if i // 4 == j // 4 else F(-1, 4))
             for i, j in combinations(range(8), 2)}
        part = [(i,) for i in range(8)]
        self.assertEqual(warm_gap(h, J, part, "drop"), F(153, 4))
        self.assertEqual(warm_gap(h, J, part, "centered"), F(9, 4))
        self.assertEqual(warm_start(h, J, part, "centered"), (0,) * 8)

    def test_centered_can_lose(self):
        h = [F(-2)] * 8
        J = {e: F(2) for e in combinations(range(8), 2)}
        part = [(0, 1, 2, 3), (4, 5, 6, 7)]
        self.assertEqual(solve_exact(h, J)[0], F(-2))
        self.assertEqual(warm_gap(h, J, part, "drop"), F(0))
        self.assertEqual(warm_gap(h, J, part, "centered"), F(2))

    def test_full_block_is_exact(self):
        h = [F(1), F(-3), F(2)]
        J = {(0, 1): F(2), (1, 2): F(-1)}
        for mode in ("drop", "centered"):
            self.assertEqual(warm_gap(h, J, [(0, 1, 2)], mode), F(0))

    def test_approx_energy_consistency(self):
        h = [F(1), F(-1)]
        J = {(0, 1): F(3)}
        for x in all_assignments(2):
            self.assertEqual(
                approx_energy(h, J, x, [(0,), (1,)], "centered"),
                energy(h, J, x) - approx_error(h, J, x, [(0,), (1,)],
                                               "centered"))


class TestEmbedding(unittest.TestCase):
    def test_chain_generator_complete(self):
        # _chains must enumerate exactly the connected subsets
        for kind, size in [("cycle", 9), ("grid", (3, 3)), ("star", 8),
                           ("path", 8)]:
            adj = hardware_graph(kind, size)
            got = set(_chains(adj, set(adj), [], len(adj)))
            brute = set()
            for r in range(1, len(adj) + 1):
                for c in combinations(sorted(adj), r):
                    s = set(c)
                    seen = {c[0]}
                    stack = [c[0]]
                    while stack:
                        v = stack.pop()
                        for w in adj[v] & s - seen:
                            seen.add(w)
                            stack.append(w)
                    if seen == s:
                        brute.add(frozenset(s))
            self.assertEqual(got, brute, kind)

    def test_clique_min_qubits(self):
        def clique(n):
            return list(combinations(range(n), 2))
        self.assertIsNone(min_qubits(3, clique(3),
                                     hardware_graph("path", 9)))
        self.assertIsNone(min_qubits(3, clique(3),
                                     hardware_graph("star", 9)))
        self.assertEqual(min_qubits(3, clique(3),
                                    hardware_graph("cycle", 9)), 9)
        self.assertEqual(min_qubits(3, clique(3),
                                    hardware_graph("grid", (3, 3))), 4)
        self.assertEqual(min_qubits(4, clique(4),
                                    hardware_graph("grid", (3, 3))), 9)
        self.assertIsNone(min_qubits(5, clique(5),
                                     hardware_graph("grid", (3, 3))))
        self.assertEqual(min_qubits(5, clique(5),
                                    hardware_graph("complete", 9)), 5)

    def test_embedding_returned_is_valid(self):
        adj = hardware_graph("grid", (4, 4))
        emb = can_embed(4, list(combinations(range(4), 2)), adj,
                        max_chain=3)
        self.assertIsNotNone(emb)
        self.assertTrue(embedding_valid(list(combinations(range(4), 2)),
                                        emb, adj))
        self.assertIsNone(can_embed(4, list(combinations(range(4), 2)),
                                    adj, max_chain=2))
        self.assertIsNone(can_embed(5, list(combinations(range(5), 2)),
                                    adj, max_chain=3))

    def test_sparse_logical_graphs(self):
        c5 = [(i, (i + 1) % 5) for i in range(5)]
        self.assertIsNone(min_qubits(5, c5, hardware_graph("path", 8)))
        self.assertEqual(min_qubits(5, c5, hardware_graph("grid", (3, 3))),
                         6)
        self.assertEqual(min_qubits(5, c5, hardware_graph("cycle", 8)), 8)
        star6 = [(0, i) for i in range(1, 6)]
        self.assertEqual(min_qubits(6, star6, hardware_graph("star", 8)), 6)
        self.assertEqual(min_qubits(6, star6,
                                    hardware_graph("grid", (3, 3))), 7)


class TestRefinement(unittest.TestCase):
    def test_bcd_never_worsens_and_closes_gap(self):
        edges = list(combinations(range(6), 2))
        part = [(0, 1, 2), (3, 4, 5)]
        # a sample of sign patterns (full census is in the benchmark)
        for js in product([-1, 1], repeat=15):
            if sum(1 for v in js if v > 0) % 5:
                continue
            J = dict(zip(edges, js))
            h = [0] * 6
            x = warm_start(h, J, part, "centered")
            x1, hist = block_coordinate_refine(h, J, part, x, rounds=3)
            self.assertLessEqual(energy(h, J, x1), energy(h, J, x))
            self.assertEqual(hist, sorted(hist, reverse=True))
            xf = local_flip_refine(h, J, x)
            self.assertLessEqual(energy(h, J, xf), energy(h, J, x))
            for i in range(6):
                cand = list(xf)
                cand[i] ^= 1
                self.assertGreaterEqual(energy(h, J, tuple(cand)),
                                        energy(h, J, xf))


if __name__ == "__main__":
    unittest.main()
