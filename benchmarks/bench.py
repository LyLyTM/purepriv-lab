"""Benchmark 8 tables for purepriv-lab.  Run: python3 -m benchmarks.bench"""
import itertools
import math
import random
import time
from collections import defaultdict
from fractions import Fraction

from purepriv.core import (
    all_partitions, balanced_partitions, block_partitions, bucket_supports,
    cut_size, edge_list, edge_neighbours, expected_value, k_supports,
    max_log_ratio, mechanism_probs, node_neighbours, overlap_advantage,
    partition_mechanism, planted_sbm, random_graph, support_overlap,
    support_scores, truncated_delta,
)

PLANTED12 = sum(1 << v for v in range(6, 12))


def eps(alpha):
    return 2 * math.log(float(alpha))


def table1_audit():
    print("== 1. Privacy audit exact (n=8, planted SBM seed 1) ==")
    adj = planted_sbm(8, 0.8, 0.2, 1)
    for alpha in (Fraction(5, 4), Fraction(3, 2), Fraction(2)):
        lr, ratio = max_log_ratio(adj, alpha, edge_neighbours(adj))
        print(f" edge-adj alpha={alpha} eps={eps(alpha):.3f} "
              f"max log-ratio={lr:.4f} ratio/bound={float(ratio/alpha**2):.3f}")
    alpha = Fraction(3, 2)
    worst = max(max_log_ratio(adj, alpha, node_neighbours(adj, v),
                              balanced_partitions(8), score="internal")[0]
                for v in range(8))
    print(f" node-adj alpha=3/2 max log-ratio={worst:.4f} "
          f"= {worst/eps(alpha):.2f} x edge-epsilon (bound would be "
          f"{7*eps(alpha):.3f} at Delta=n-1)")
    for k in (4, 8, 16, 32, 64, 127):
        delta, worst_edge = truncated_delta(adj, alpha, k, score="internal")
        print(f" top-{k} truncation delta={float(delta):.4f} "
              f"worst neighbour edge={worst_edge}")


def table2_maxcut_utility():
    print("== 2. MaxCut utility vs alpha (n=10, p=0.5, 30 graphs) ==")
    for alpha in (Fraction(1), Fraction(11, 10), Fraction(5, 4),
                  Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5)):
        reg = ratio = popt = Fraction(0)
        for seed in range(30):
            adj = random_graph(10, 0.5, seed)
            _, scores, probs = partition_mechanism(adj, alpha)
            opt = max(scores)
            reg += opt - expected_value(probs, scores)
            ratio += expected_value(probs, scores) / opt
            popt += sum(p for p, s in zip(probs, scores) if s == opt)
        print(f" alpha={alpha} eps={eps(alpha):.3f} regret={float(reg/30):.3f} "
              f"E[cut]/opt={float(ratio/30):.4f} P(opt)={float(popt/30):.4f}")


def table3_regret_scaling():
    print("== 3. Additive regret scaling in n (p=0.5, 20 graphs each) ==")
    for n in (6, 8, 10, 12):
        for alpha in (Fraction(5, 4), Fraction(3, 2)):
            reg = Fraction(0)
            m_total = 0
            for seed in range(20):
                adj = random_graph(n, 0.5, seed)
                _, scores, probs = partition_mechanism(adj, alpha)
                reg += max(scores) - expected_value(probs, scores)
                m_total += len(edge_list(adj))
            print(f" n={n} alpha={alpha} regret={float(reg/20):.3f} "
                  f"m~{m_total/20:.1f} regret/m={float(reg/20)/(m_total/20):.4f}")


def table4_sbm_recovery():
    print("== 4. SBM weak recovery, balanced internal score "
          "(n=12, 25 graphs/cell) ==")
    bal = balanced_partitions(12)
    print(" advantage 0=chance 1=exact; uniform baseline is 0.2165 at n=12 "
          "(finite-n |correlation| of a random balanced split)")
    for p_in, p_out in ((0.55, 0.45), (0.65, 0.35), (0.75, 0.25), (0.9, 0.1)):
        row = []
        for alpha in (Fraction(1), Fraction(11, 10), Fraction(5, 4),
                      Fraction(3, 2), Fraction(2), Fraction(4)):
            adv = Fraction(0)
            for seed in range(25):
                adj = planted_sbm(12, p_in, p_out, 100 + seed)
                cands, _, probs = partition_mechanism(
                    adj, alpha, bal, score="internal")
                adv += expected_value(
                    probs, [overlap_advantage(m, PLANTED12, 12) for m in cands])
            row.append(f"a={alpha}:{float(adv/25):.4f}")
        print(f" p_in={p_in} p_out={p_out} " + " ".join(row))


def table5_sketch():
    print("== 5. Sketch (block-constant) vs full, same epsilon "
          "(n=12 SBM 0.8/0.2, 20 graphs) ==")
    variants = [
        ("aligned r=4", [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)]),
        ("aligned r=6", [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11)]),
        ("misaligned r=4", [(0, 6, 1), (7, 2, 8), (3, 9, 4), (10, 5, 11)]),
        ("misaligned r=6", [(0, 6), (1, 7), (2, 8), (3, 9), (4, 10), (5, 11)]),
        ("full balanced", None),
    ]
    bal = balanced_partitions(12)
    for name, blocks in variants:
        cand = bal if blocks is None else [
            m for m in block_partitions(12, blocks) if bin(m).count("1") == 6]
        for alpha in (Fraction(5, 4), Fraction(3, 2), Fraction(10)):
            adv = reg = Fraction(0)
            for seed in range(20):
                adj = planted_sbm(12, 0.8, 0.2, seed)
                cands, scores, probs = partition_mechanism(
                    adj, alpha, cand, score="internal")
                adv += expected_value(
                    probs, [overlap_advantage(m, PLANTED12, 12) for m in cands])
                _, full_scores, _ = partition_mechanism(
                    adj, alpha, bal, score="internal")
                reg += max(full_scores) - expected_value(probs, scores)
            print(f" {name} cand={len(cand)} alpha={alpha} "
                  f"adv={float(adv/20):.4f} regret={float(reg/20):.3f}")


def table6_sparse():
    print("== 6. Sparse support selection (d=12, k=3, 15 censuses) ==")
    for alpha in (Fraction(11, 10), Fraction(5, 4), Fraction(3, 2)):
        for name, make, penalty in (
                ("k-sparse C(12,3)", lambda: k_supports(12, 3), 0),
                ("all subsets, penalty 5", lambda: [set(c) for r in range(13)
                 for c in itertools.combinations(range(12), r)], 5),
                ("all subsets, penalty 0", lambda: [set(c) for r in range(13)
                 for c in itertools.combinations(range(12), r)], 0),
                ("bucket sketch size3x1", lambda: bucket_supports(12, 3, 1), 0)):
            ov = size = Fraction(0)
            for seed in range(15):
                rng = random.Random(seed)
                truth = set(rng.sample(range(12), 3))
                counts = [rng.randint(8, 14) if i in truth
                          else rng.randint(0, 6) for i in range(12)]
                sups = make()
                scores = [s - penalty * len(x) for s, x in
                          zip(support_scores(counts, sups), sups)]
                probs = mechanism_probs(scores, alpha)
                ov += expected_value(
                    probs, [support_overlap(x, truth) for x in sups])
                size += expected_value(probs, [len(x) for x in sups])
            print(f" alpha={alpha} {name} cand={len(make())} "
                  f"overlap={float(ov/15):.4f} E|sup|={float(size/15):.2f}")


def table7_composition():
    print("== 7. Composition: split eps (alpha_total=2) into t releases "
          "(n=10 MaxCut, 20 graphs; alpha_t irrational so float). "
          "Oracle best-of-t uses the private graph to select, so it is "
          "NOT free post-processing; honest pick = one draw. ==")
    for t in (1, 2, 4, 8, 16):
        total = honest = 0.0
        for seed in range(20):
            adj = random_graph(10, 0.5, seed)
            scores = [cut_size(adj, m) for m in all_partitions(10)]
            a_t = 2 ** (1 / t)
            weights = [a_t ** s for s in scores]
            z = sum(weights)
            dist = defaultdict(float)
            for w, s in zip(weights, scores):
                dist[s] += w / z
            cdf = prev = emax = 0.0
            for v in sorted(dist):
                cdf += dist[v]
                emax += v * (cdf ** t - prev ** t)
                prev = cdf
            total += emax
            honest += sum(v * pr for v, pr in dist.items())
        print(f" t={t} E[oracle best]={total/20:.3f} E[honest draw]={honest/20:.3f}")


def table8_candidate_counts():
    print("== 8. Candidate-space size: full vs sketch (enumeration cost) ==")
    for n in (10, 12, 16, 20, 30):
        print(f" n={n} full partitions=2^{n-1}={2**(n-1)} "
              f"balanced=C({n-1},{n//2})={math.comb(n-1, n//2)} "
              f"sketch r=6: 2^5=32, r=10: 2^9=512")
    for n in (10, 12, 14):
        adj = random_graph(n, 0.5, 0)
        start = time.perf_counter()
        partition_mechanism(adj, Fraction(3, 2))
        print(f" enumerate+score n={n}: {time.perf_counter()-start:.3f}s "
              f"({2**(n-1)} candidates, exact Fraction weights)")


if __name__ == "__main__":
    start = time.perf_counter()
    for fn in (table1_audit, table2_maxcut_utility, table3_regret_scaling,
               table4_sbm_recovery, table5_sketch, table6_sparse,
               table7_composition, table8_candidate_counts):
        fn()
    print(f"total {time.perf_counter()-start:.1f}s")
