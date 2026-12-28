"""Benchmark tables for decoembed-lab (exact arithmetic throughout).

Run:  python3 benchmarks/bench.py
Sign-pattern censuses use integer bitmask arithmetic (the centered
objective is doubled to stay integral); everything else uses the
Fraction API of decoembed_lab.  Both are exact.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from decoembed_lab import (  # noqa: E402
    approx_error, can_embed, cut_mass, error_range, gap_bound,
    greedy_block, greedy_partition, hardware_graph, min_qubits,
    optimal_block, retained_mass, retained_of_subset, solve_exact,
    total_mass, warm_gap, warm_start,
)


print("== 1. One cut edge J=2: drop vs centered error over (x_i, x_j) ==")
for mode in ("drop", "centered"):
    errs = [approx_error([0, 0], {(0, 1): F(2)}, x, [(0,), (1,)], mode)
            for x in product([0, 1], repeat=2)]
    mean = sum(errs) / 4
    var = sum(e * e for e in errs) / 4 - mean * mean
    print(f"  {mode:9s} errors={errs} range={max(errs)-min(errs)} "
          f"mean|e|={sum(abs(e) for e in errs)/4} var={var}")


# --- fast integer census helpers (h, J integers; centered doubled) -------
def census_n4(partition):
    """All h in {-1,0,1}^4, J in {-1,1}^6 on the complete graph."""
    edges = list(combinations(range(4), 2))
    block = {}
    for idx, part in enumerate(partition):
        for v in part:
            block[v] = idx
    stats = {m: Counter() for m in ("drop", "centered")}
    worse = 0
    total = 0
    for h in product([-1, 0, 1], repeat=4):
        for js in product([-1, 1], repeat=6):
            energies = []
            for mask in range(16):
                e = sum(h[i] for i in range(4) if mask >> i & 1)
                e += sum(w for (i, j), w in zip(edges, js)
                         if mask >> i & 1 and mask >> j & 1)
                energies.append(e)
            opt = min(energies)
            gaps = {}
            for mode in ("drop", "centered"):
                mask = 0
                for part in partition:
                    best = None
                    for bits in range(1 << len(part)):
                        cand = {v: (bits >> t) & 1
                                for t, v in enumerate(part)}
                        # doubled objective keeps centered integral
                        val = 2 * sum(h[i] * cand[i] for i in part)
                        for (i, j), w in zip(edges, js):
                            if block[i] == block[j] and i in cand:
                                val += 2 * w * cand[i] * cand[j]
                            elif mode == "centered" and i in cand:
                                val += w * cand[i]
                            elif mode == "centered" and j in cand:
                                val += w * cand[j]
                        if best is None or val < best[0]:
                            best = (val, bits)
                    for t, v in enumerate(part):
                        if best[1] >> t & 1:
                            mask |= 1 << v
                gaps[mode] = energies[mask] - opt
                stats[mode][gaps[mode]] += 1
            worse += gaps["centered"] > gaps["drop"]
            total += 1
    return stats, worse, total


print("\n== 2. Warm-start gap census, n=4 complete, 5184 instances ==")
for partition in ([(0, 1), (2, 3)], [(0,), (1, 2, 3)],
                  [(0,), (1,), (2,), (3,)]):
    stats, worse, total = census_n4(partition)
    for mode in ("drop", "centered"):
        dist = stats[mode]
        mean = F(sum(g * c for g, c in dist.items()), total)
        print(f"  {partition} {mode:9s} mean gap={mean} "
              f"(~{float(mean):.3f}) max={max(dist)} "
              f"optimal={dist[0]}/{total}")
    print(f"    centered strictly worse than drop in {worse}/{total}")

print("\n== 3. Exact error range vs a-priori bound, n=4 signs, 2+2 ==")
edges4 = list(combinations(range(4), 2))
for mode in ("drop", "centered"):
    dist = Counter()
    for js in product([-1, 1], repeat=6):
        J = dict(zip(edges4, js))
        dist[error_range([0] * 4, J, [(0, 1), (2, 3)], mode)] += 1
    bound = gap_bound(dict(zip(edges4, [1] * 6)), [(0, 1), (2, 3)], mode)
    print(f"  {mode:9s} range distribution={sorted(dist.items())} "
          f"bound={bound}")

print("\n== 4. Greedy mass-retaining block vs optimal block ==")


def clustered():
    J = {(i, j): (F(4) if i // 4 == j // 4 else F(1, 4))
         for i, j in combinations(range(8), 2)}
    return [F(1)] * 8, J


def chainw():
    J = {(i, i + 1): F(8 - i) for i in range(7)}
    J.update({(i, i + 2): F(1, 2) for i in range(6)})
    return [F(0)] * 8, J


def trap():
    return [F(0)] * 5, {(0, 1): F(10), (0, 2): F(9), (2, 3): F(9),
                         (2, 4): F(9), (3, 4): F(9)}


for name, (h, J) in [("clustered", clustered()), ("chain", chainw()),
                     ("trap", trap())]:
    for k in range(2, min(6, len(h)) + 1):
        opt = optimal_block(h, J, k)
        greedy = [(retained_of_subset(h, J, greedy_block(h, J, s, k)), s)
                  for s in range(len(h))]
        print(f"  {name:9s} k={k} optimal={opt[0]} {opt[1]} "
              f"greedy best={max(greedy)[0]} worst={min(greedy)[0]} "
              f"seeds optimal={sum(g[0] == opt[0] for g in greedy)}/"
              f"{len(h)}")

print("\n== 5. Partition choice on a clustered instance (n=8) ==")
h = [F(-1)] * 8
J = {(i, j): (F(4) if i // 4 == j // 4 else F(-1, 4))
     for i, j in combinations(range(8), 2)}
print(f"  optimum={solve_exact(h, J)} total mass={total_mass(h, J)}")
for name, part in [("contiguous", [(0, 1, 2, 3), (4, 5, 6, 7)]),
                   ("interleaved", [(0, 2, 4, 6), (1, 3, 5, 7)]),
                   ("greedy", greedy_partition(h, J, 4))]:
    print(f"  {name:12s} {part} retained="
          f"{retained_mass(h, J, part)}/{total_mass(h, J)} "
          f"cut={cut_mass(J, part)} gap drop/centered="
          f"{warm_gap(h, J, part, 'drop')}/"
          f"{warm_gap(h, J, part, 'centered')}")

print("\n== 6. Block size tradeoff (same instance, contiguous blocks) ==")
for bs in (1, 2, 4, 8):
    part = [tuple(range(i, min(i + bs, 8))) for i in range(0, 8, bs)]
    print(f"  block={bs} retained fraction="
          f"{retained_mass(h, J, part) / total_mass(h, J)} "
          f"centered bound={gap_bound(J, part, 'centered')} "
          f"gap drop/centered={warm_gap(h, J, part, 'drop')}/"
          f"{warm_gap(h, J, part, 'centered')} "
          f"warm centered={warm_start(h, J, part, 'centered')}")

print("\n== 7. Minor-embedding cliques K_n into 9-qubit hardware ==")
for kind, size in [("path", 9), ("cycle", 9), ("star", 9),
                   ("grid", (3, 3)), ("complete", 9)]:
    adj = hardware_graph(kind, size)
    row = [(n, min_qubits(n, list(combinations(range(n), 2)), adj))
           for n in range(2, 8)]
    print(f"  {kind:9s} min qubits by n: {row}")

print("\n== 8. Grid 4x4, chain-length cap (exact search) ==")
adj = hardware_graph("grid", (4, 4))
for n in (4, 5):
    for mc in (2, 3):
        emb = can_embed(n, list(combinations(range(n), 2)), adj,
                        max_chain=mc)
        got = None if emb is None else sum(len(c) for c in emb.values())
        print(f"  K{n} max_chain={mc}: "
              f"{'impossible' if emb is None else f'{got} qubits'}")

print("\n== 9. Sparse logical graphs into hardware (min qubits) ==")
logical = [("P6", [(i, i + 1) for i in range(5)], 6),
           ("C5", [(i, (i + 1) % 5) for i in range(5)], 5),
           ("C6", [(i, (i + 1) % 6) for i in range(6)], 6),
           ("C8", [(i, (i + 1) % 8) for i in range(8)], 8),
           ("star6", [(0, i) for i in range(1, 6)], 6)]
for name, ledges, n in logical:
    row = []
    for kind, size in [("path", 8), ("cycle", 8), ("star", 8),
                       ("grid", (3, 3))]:
        row.append((kind, min_qubits(n, ledges,
                                     hardware_graph(kind, size))))
    print(f"  {name:6s} {row}")

print("\n== 10. Refinement census, n=6 complete signs (32768), 3+3 ==")
edges6 = list(combinations(range(6), 2))


def refine_census():
    cnt = {k: Counter() for k in ("warm", "bcd1", "bcd3", "flip")}
    for js in product([-1, 1], repeat=15):
        energies = [sum(w for (i, j), w in zip(edges6, js)
                        if mask >> i & 1 and mask >> j & 1)
                    for mask in range(64)]
        opt = min(energies)
        mask = 0
        for part in ((0, 1, 2), (3, 4, 5)):
            best = None
            for bits in range(8):
                cand = {v: (bits >> t) & 1 for t, v in enumerate(part)}
                val = 0
                for (i, j), w in zip(edges6, js):
                    if i in cand and j in cand:
                        val += 2 * w * cand[i] * cand[j]
                    elif i in cand:
                        val += w * cand[i]
                    elif j in cand:
                        val += w * cand[j]
                if best is None or val < best[0]:
                    best = (val, bits)
            for t, v in enumerate(part):
                if best[1] >> t & 1:
                    mask |= 1 << v
        cnt["warm"][energies[mask] - opt] += 1

        def bcd(m, rounds):
            for _ in range(rounds):
                for part in ((0, 1, 2), (3, 4, 5)):
                    clear = ~sum(1 << v for v in part)
                    cands = [(m & clear) | sum(((bits >> t) & 1) << v
                                                for t, v in enumerate(part))
                             for bits in range(8)]
                    m = min(cands, key=lambda cand: energies[cand])
            return m

        cnt["bcd1"][energies[bcd(mask, 1)] - opt] += 1
        cnt["bcd3"][energies[bcd(mask, 3)] - opt] += 1
        m = mask
        improved = True
        while improved:
            improved = False
            for i in range(6):
                if energies[m ^ (1 << i)] < energies[m]:
                    m ^= 1 << i
                    improved = True
                    break
        cnt["flip"][energies[m] - opt] += 1
    return cnt


for name, dist in refine_census().items():
    tot = sum(dist.values())
    mean = F(sum(g * c for g, c in dist.items()), tot)
    print(f"  {name:5s} gap distribution={sorted(dist.items())} "
          f"mean={mean} (~{float(mean):.4f}) optimal={dist[0]}/{tot}")

print("\n== 11. Centered can lose: a concrete reversal ==")
h2 = [F(-2)] * 8
J2 = {(i, j): (F(2) if i // 4 == j // 4 else F(2))
      for i, j in combinations(range(8), 2)}
# uniform J=2, h=-2: optimum picks exactly one variable
part = [(0, 1, 2, 3), (4, 5, 6, 7)]
print(f"  uniform J=2 h=-2 optimum={solve_exact(h2, J2)} "
      f"gap drop={warm_gap(h2, J2, part, 'drop')} "
      f"gap centered={warm_gap(h2, J2, part, 'centered')} "
      f"warm drop={warm_start(h2, J2, part, 'drop')} "
      f"warm centered={warm_start(h2, J2, part, 'centered')}")

print("\n== 12. Mass retained by greedy partition vs block size ==")
h3, J3 = clustered()
for bs in (1, 2, 3, 4, 6, 8):
    part = greedy_partition(h3, J3, bs)
    print(f"  block<={bs} partition={part} retained="
          f"{retained_mass(h3, J3, part)}/{total_mass(h3, J3)}")

if __name__ == "__main__":
    pass
