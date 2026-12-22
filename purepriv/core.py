"""Exact simulation of pure-DP exponential mechanisms on structured outputs.

Reconstruction inspired only by the abstract of arXiv:2612.34609
("Pure Privacy for Structured Problems in Polynomial Time", Chen,
Sridharan & Steurer, submitted 21/12/2026).  This is NOT a reproduction
of the paper: the abstract describes a sketch-and-decode exponential
mechanism whose cost scales with intrinsic dimension.  Here we make the
smallest exact analogue that can be audited end to end:

* Output space = bipartitions of n labelled vertices (vertex 0 fixed on
  side A, so 2^(n-1) outputs), or k-subsets of d coordinates.
* Score = cut size (graph problems) or captured votes (sparse support).
  Under edge adjacency (flip one edge) / one-vote adjacency the score
  sensitivity is exactly Delta = 1.
* Exponential mechanism with rational base alpha:  P(y) ~ alpha^score(y).
  This is pure epsilon-DP with epsilon = 2 ln(alpha) (Delta = 1), and
  every probability / expectation below is an exact Fraction.
* "Sketch" = restrict the output space to partitions constant on r
  blocks (intrinsic dimension r instead of n), or supports that are
  unions of whole coordinate buckets.  Same epsilon, far fewer
  candidates, but a bias floor when the truth does not respect the sketch.
* Contrasts that break or strain pure DP: top-K truncation (support
  changes between neighbours, so delta > 0 exactly), and node adjacency
  (sensitivity n-1, so the true privacy loss is (n-1) * epsilon).

Standard library only.
"""

from __future__ import annotations

import itertools
import math
import random
from fractions import Fraction


# ---------------------------------------------------------------- graphs

def graph_from_edges(n, edges):
    """Adjacency as tuple of bitmasks."""
    adj = [0] * n
    for a, b in edges:
        if a == b:
            raise ValueError("self loop")
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return tuple(adj)


def edge_list(adj):
    n = len(adj)
    return [(a, b) for a in range(n) for b in range(a + 1, n)
            if (adj[a] >> b) & 1]


def flip_edge(adj, a, b):
    adj = list(adj)
    adj[a] ^= 1 << b
    adj[b] ^= 1 << a
    return tuple(adj)


def planted_sbm(n, p_in, p_out, seed):
    """Two equal communities (first half / second half), seeded sample."""
    rng = random.Random(seed)
    edges = []
    half = n // 2
    for a in range(n):
        for b in range(a + 1, n):
            p = p_in if (a < half) == (b < half) else p_out
            if rng.random() < p:
                edges.append((a, b))
    return graph_from_edges(n, edges)


def random_graph(n, p, seed):
    rng = random.Random(seed)
    edges = [(a, b) for a in range(n) for b in range(a + 1, n)
             if rng.random() < p]
    return graph_from_edges(n, edges)


# ------------------------------------------------------------- partitions

def all_partitions(n):
    """Side-B masks with vertex 0 fixed on side A: 2^(n-1) masks."""
    return list(range(1 << (n - 1)))


def cut_size(adj, mask_b):
    """Edges crossing between side B (mask_b, vertex 0 never in B) and A."""
    n = len(adj)
    total = 0
    for a in range(n):
        in_b = (mask_b >> a) & 1 if a else 0
        nbrs = adj[a]
        for b in range(a + 1, n):
            if (nbrs >> b) & 1:
                in_b2 = (mask_b >> b) & 1 if b else 0
                if in_b != in_b2:
                    total += 1
    return total


def balanced_partitions(n):
    """Side-B masks with |B| = n/2 and vertex 0 in A (n even).

    Community recovery needs this constraint: unconstrained, the
    internal-edge score is maximised by the trivial all-in-A partition.
    """
    if n % 2:
        raise ValueError("n must be even")
    out = []
    for combo in itertools.combinations(range(1, n), n // 2):
        mask = 0
        for v in combo:
            mask |= 1 << v
        out.append(mask)
    return out


def block_partitions(n, blocks):
    """Partitions constant on each block; block of vertex 0 fixed to A.

    blocks: list of tuples partitioning range(n).  Returns side-B masks;
    there are 2^(len(blocks)-1) of them -- the sketched output space.
    """
    flat = sorted(v for blk in blocks for v in blk)
    if flat != list(range(n)):
        raise ValueError("blocks must partition range(n)")
    free = [blk for blk in blocks if 0 not in blk]
    out = []
    for choice in range(1 << len(free)):
        mask = 0
        for i, blk in enumerate(free):
            if (choice >> i) & 1:
                for v in blk:
                    if v:
                        mask |= 1 << v
        out.append(mask)
    return out


def overlap_advantage(mask_b, planted_mask_b, n):
    """|correlation| between output signs and planted signs, in [0, 1].

    0 = no better than chance, 1 = exact recovery (up to complement).
    Returned as an exact Fraction: |n - 2 * hamming| / n where hamming
    counts disagreements with vertex 0 anchored on side A in both.
    """
    diff = bin(mask_b ^ planted_mask_b).count("1")
    # vertex 0 is in A in both, so diff already counts sign disagreements
    # among vertices 1..n-1; sign correlation = 1 - 2*diff/n.
    return abs(Fraction(n - 2 * diff, n))


# ------------------------------------------------- exponential mechanism

def mechanism_probs(scores, alpha):
    """Exact probabilities P(y) ~ alpha^score(y); alpha a Fraction > 0.

    Pure epsilon-DP with epsilon = 2 * Delta * ln(alpha) when the score
    sensitivity is Delta.  alpha = 1 gives the uniform distribution.
    """
    if alpha <= 0:
        raise ValueError("alpha must be positive")
    weights = [alpha ** s for s in scores]
    z = sum(weights)
    return [w / z for w in weights]


def expected_value(probs, values):
    return sum(p * v for p, v in zip(probs, values))


def partition_mechanism(adj, alpha, candidates=None, score="cut"):
    """Return (candidates, scores, probs).

    score="cut"      -> MaxCut: reward crossing edges.
    score="internal" -> community recovery: reward edges inside parts
                        (planted communities are dense inside, so the
                        planted partition near-minimises the cut).
    Both have sensitivity exactly 1 under edge adjacency.
    """
    n = len(adj)
    if candidates is None:
        candidates = all_partitions(n)
    if score == "cut":
        scores = [cut_size(adj, m) for m in candidates]
    elif score == "internal":
        m_edges = len(edge_list(adj))
        scores = [m_edges - cut_size(adj, m) for m in candidates]
    else:
        raise ValueError("score must be 'cut' or 'internal'")
    probs = mechanism_probs(scores, alpha)
    return candidates, scores, probs


def max_log_ratio(adj, alpha, neighbours, candidates=None, score="cut"):
    """Exact privacy audit: max over neighbours G' and outputs y of
    ln(P_G(y) / P_G'(y)), returned as float, plus the exact max ratio
    as a Fraction.  Pure epsilon-DP needs ratio <= alpha^(2*Delta)."""
    _, _, probs = partition_mechanism(adj, alpha, candidates, score)
    best = Fraction(0)
    for nb in neighbours:
        _, _, probs_nb = partition_mechanism(nb, alpha, candidates, score)
        for p, q in zip(probs, probs_nb):
            ratio = p / q
            if ratio > best:
                best = ratio
    return math.log(float(best)), best


def edge_neighbours(adj):
    n = len(adj)
    return [flip_edge(adj, a, b)
            for a in range(n) for b in range(a + 1, n)]


def node_neighbours(adj, v):
    """All graphs differing from adj only in edges incident to v."""
    n = len(adj)
    others = [u for u in range(n) if u != v]
    out = []
    for choice in range(1 << len(others)):
        new = list(adj)
        for u in others:
            new[u] &= ~(1 << v)
        new[v] = 0
        for i, u in enumerate(others):
            if (choice >> i) & 1:
                new[v] |= 1 << u
                new[u] |= 1 << v
        out.append(tuple(new))
    return out


def truncated_delta(adj, alpha, k, score="cut"):
    """Exact delta of the top-K truncated mechanism under edge adjacency.

    Keep only the K highest-score partitions (ties broken by mask).
    Neighbours can have different supports, so pure DP fails:
    delta = max over neighbours G' of P_G(support_G \\ support_G').
    Returns (delta Fraction, worst neighbour edge)."""
    n = len(adj)
    cands = all_partitions(n)
    scores = [cut_size(adj, m) if score=="cut" else -cut_size(adj, m) for m in cands]
    order = sorted(range(len(cands)), key=lambda i: (-scores[i], cands[i]))
    support = set(order[:k])
    probs = mechanism_probs([scores[i] for i in sorted(support)], alpha)
    prob_of = {i: p for i, p in zip(sorted(support), probs)}
    best = Fraction(0)
    worst = None
    for a in range(n):
        for b in range(a + 1, n):
            nb = flip_edge(adj, a, b)
            nb_scores = [cut_size(nb, m) if score=="cut" else -cut_size(nb, m) for m in cands]
            nb_order = sorted(range(len(cands)),
                              key=lambda i: (-nb_scores[i], cands[i]))
            nb_support = set(nb_order[:k])
            leak = sum(prob_of[i] for i in support - nb_support)
            if leak > best:
                best = leak
                worst = (a, b)
    return best, worst


# ------------------------------------------------------- sparse supports

def support_scores(counts, supports):
    """Score of a support = votes captured.  One voter changing their
    vote changes any support's score by at most 1 (Delta = 1)."""
    return [sum(counts[i] for i in sup) for sup in supports]


def k_supports(d, k):
    return [set(c) for c in itertools.combinations(range(d), k)]


def bucket_supports(d, bucket_size, n_buckets_chosen):
    """Sketched supports: unions of whole consecutive buckets."""
    if d % bucket_size:
        raise ValueError("bucket_size must divide d")
    buckets = [set(range(i, i + bucket_size))
               for i in range(0, d, bucket_size)]
    out = []
    for combo in itertools.combinations(range(len(buckets)),
                                        n_buckets_chosen):
        sup = set()
        for i in combo:
            sup |= buckets[i]
        out.append(sup)
    return out


def support_overlap(support, truth):
    if not truth:
        return Fraction(1)
    return Fraction(len(support & truth), len(truth))


# ------------------------------------------------------------ composition

def split_epsilon_alpha(alpha_total, t):
    """Alpha per release when splitting epsilon into t equal pure-DP
    releases: alpha_t = alpha_total^(1/t).  Only exact for t a power
    that keeps alpha rational; here we return float epsilon instead."""
    return 2 * math.log(float(alpha_total)) / t
