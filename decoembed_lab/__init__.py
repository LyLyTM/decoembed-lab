"""Exact-arithmetic lab for QUBO decomposition + minor-embedding.

Inspired only by the abstract of arXiv:2612.40045 (Decoembedder).  This
module formalises, with exact ``Fraction`` arithmetic and brute-force
censuses on small instances, three checkable pieces of that idea:

* splitting a QUBO ``E(x) = sum_i h_i x_i + sum_{i<j} J_ij x_i x_j``
  (``x_i`` in ``{0, 1}``) into blocks, retaining as much coefficient
  *mass* ``|h_i|``, ``|J_ij|`` inside blocks as possible;
* the *centered* treatment of cut interactions: replace a cut term
  ``J x_i x_j`` by ``J (x_i + x_j) / 2`` (each endpoint's block sees the
  other variable at its midpoint ``1/2``), which halves the error range
  compared with dropping the term, at no extra embedding cost;
* minor-embedding a logical (block) graph into a hardware graph:
  each logical variable becomes a connected chain of physical qubits,
  chains are disjoint, and every logical edge needs at least one
  hardware edge between the corresponding chains.

Everything is standard library only; enumeration is exact.
"""

from fractions import Fraction
from itertools import combinations

__all__ = [
    "energy", "total_mass", "retained_mass", "cut_mass", "cut_edges",
    "approx_energy", "approx_error", "error_range", "gap_bound",
    "solve_exact", "warm_start", "warm_gap",
    "greedy_block", "optimal_block", "greedy_partition",
    "retained_of_subset",
    "hardware_graph", "can_embed", "min_qubits", "embedding_valid",
    "block_coordinate_refine", "local_flip_refine",
    "all_assignments",
]


def _edges(J):
    """Normalise a J dict to sorted (i, j) keys with i < j, dropping zeros."""
    out = {}
    for (i, j), v in J.items():
        if i == j:
            raise ValueError("self-loop in J")
        key = (i, j) if i < j else (j, i)
        out[key] = out.get(key, Fraction(0)) + Fraction(v)
    return {k: v for k, v in out.items() if v != 0}


def all_assignments(n):
    for mask in range(1 << n):
        yield tuple((mask >> i) & 1 for i in range(n))


def _energy(hf, edges, x):
    total = sum(hf[i] * x[i] for i in range(len(hf)) if x[i])
    for (i, j), v in edges.items():
        if x[i] and x[j]:
            total += v
    return total


def energy(h, J, x):
    """Exact QUBO energy at assignment x (tuple of 0/1)."""
    return _energy([Fraction(v) for v in h], _edges(J), x)


def total_mass(h, J):
    return sum((abs(Fraction(v)) for v in h), Fraction(0)) + sum(
        (abs(v) for v in _edges(J).values()), Fraction(0))


def _block_of(partition):
    block = {}
    for idx, part in enumerate(partition):
        for v in part:
            if v in block:
                raise ValueError("variable in two blocks")
            block[v] = idx
    return block


def cut_edges(J, partition):
    block = _block_of(partition)
    return {e: v for e, v in _edges(J).items() if block[e[0]] != block[e[1]]}


def cut_mass(J, partition):
    return sum((abs(v) for v in cut_edges(J, partition).values()), Fraction(0))


def retained_mass(h, J, partition):
    """Coefficient mass kept inside blocks (all h, internal J)."""
    return total_mass(h, J) - cut_mass(J, partition)


def retained_of_subset(h, J, subset):
    """Mass a single block would retain: |h| on it + internal |J|."""
    s = set(subset)
    total = sum(abs(Fraction(h[i])) for i in s)
    for (i, j), v in _edges(J).items():
        if i in s and j in s:
            total += abs(v)
    return total


def approx_energy(h, J, x, partition, mode="centered"):
    """Decomposed approximation of the energy.

    mode="drop":     cut terms are dropped entirely.
    mode="centered": cut term J x_i x_j is replaced by J (x_i + x_j)/2,
                     i.e. each block prices the far endpoint at 1/2.
    """
    if mode not in ("drop", "centered"):
        raise ValueError(mode)
    block = _block_of(partition)
    total = sum(Fraction(h[i]) * x[i] for i in range(len(h)))
    for (i, j), v in _edges(J).items():
        if block[i] == block[j]:
            total += v * x[i] * x[j]
        elif mode == "centered":
            total += v * Fraction(x[i] + x[j], 2)
    return total


def approx_error(h, J, x, partition, mode="centered"):
    """E(x) - E_approx(x); depends only on cut edges."""
    return energy(h, J, x) - approx_energy(h, J, x, partition, mode)


def error_range(h, J, partition, mode="centered"):
    """Exact max-min of the approximation error over all assignments."""
    errs = [approx_error(h, J, x, partition, mode)
            for x in all_assignments(len(h))]
    return max(errs) - min(errs)


def gap_bound(J, partition, mode="centered"):
    """A-priori bound on the warm-start optimality gap.

    If xhat minimises the approximation and x* the true energy, then
    E(xhat) - E(x*) <= max_x e(x) - min_x e(x) where e is the error.
    Per cut edge the error range is |J| when dropped and |J|/2 when
    centered, so the bound is the cut mass, resp. half of it.
    """
    cm = cut_mass(J, partition)
    return cm if mode == "drop" else cm / 2


def solve_exact(h, J):
    """Brute-force optimum: (best energy, best assignment)."""
    hf = [Fraction(v) for v in h]
    edges = _edges(J)
    best = None
    for x in all_assignments(len(h)):
        e = _energy(hf, edges, x)
        if best is None or e < best[0]:
            best = (e, x)
    return best


def _solve_block(h, J, partition, mode):
    """Solve each block's approximate subproblem exactly, independently."""
    block = _block_of(partition)
    edges = _edges(J)
    x = [0] * len(h)
    for part in partition:
        part = list(part)
        best = None
        for bits in all_assignments(len(part)):
            cand = dict(zip(part, bits))
            val = sum(Fraction(h[i]) * cand[i] for i in part)
            for (i, j), v in edges.items():
                if block[i] == block[j] and i in cand:
                    val += v * cand[i] * cand[j]
                elif mode == "centered" and i in cand and block[i] != block[j]:
                    val += v * Fraction(cand[i], 2)
                elif mode == "centered" and j in cand and block[i] != block[j]:
                    val += v * Fraction(cand[j], 2)
            if best is None or val < best[0]:
                best = (val, bits)
        for v, b in zip(part, best[1]):
            x[v] = b
    return tuple(x)


def warm_start(h, J, partition, mode="centered"):
    return _solve_block(h, J, partition, mode)


def warm_gap(h, J, partition, mode="centered"):
    """True optimality gap of the decomposed warm start (exact)."""
    xhat = warm_start(h, J, partition, mode)
    return energy(h, J, xhat) - solve_exact(h, J)[0]


def greedy_block(h, J, seed, k, available=None):
    """Grow a block of size k from seed, always adding the variable with
    the largest incremental retained mass |h_v| + sum_{u in block} |J_uv|.
    Ties break to the smallest index (deterministic)."""
    edges = _edges(J)
    pool = set(range(len(h))) if available is None else set(available)
    if seed not in pool:
        raise ValueError("seed not available")
    block = [seed]
    pool.discard(seed)
    while len(block) < k and pool:
        def gain(v):
            g = abs(Fraction(h[v]))
            for u in block:
                g += abs(edges.get((min(u, v), max(u, v)), Fraction(0)))
            return g
        nxt = max(sorted(pool), key=gain)
        block.append(nxt)
        pool.discard(nxt)
    return tuple(sorted(block))


def optimal_block(h, J, k, available=None):
    """Subset of size k maximising retained mass (exact census)."""
    pool = list(range(len(h))) if available is None else sorted(available)
    best = None
    for subset in combinations(pool, k):
        mass = retained_of_subset(h, J, subset)
        if best is None or mass > best[0]:
            best = (mass, subset)
    return best  # (mass, subset)


def greedy_partition(h, J, block_size):
    """Repeatedly peel off a greedy mass-retaining block.

    Each block is seeded at the remaining variable with the largest
    total incident mass |h_i| + sum_j |J_ij| (ties: smallest index).
    """
    edges = _edges(J)
    remaining = set(range(len(h)))
    partition = []
    while remaining:
        def incident(v):
            g = abs(Fraction(h[v]))
            for (i, j), w in edges.items():
                if i == v or j == v:
                    g += abs(w)
            return g
        seed = max(sorted(remaining), key=incident)
        k = min(block_size, len(remaining))
        block = greedy_block(h, J, seed, k, available=remaining)
        partition.append(block)
        remaining -= set(block)
    return partition


# --------------------------------------------------------------------------
# Minor-embedding into hardware graphs
# --------------------------------------------------------------------------

def hardware_graph(kind, size):
    """Adjacency dict of a small hardware topology.

    kind: "path", "cycle", "star", "complete" on `size` qubits, or
    "grid" with size = (rows, cols).
    """
    if kind == "grid":
        rows, cols = size
        adj = {r * cols + c: set() for r in range(rows) for c in range(cols)}
        for r in range(rows):
            for c in range(cols):
                v = r * cols + c
                if r + 1 < rows:
                    adj[v].add(v + cols)
                    adj[v + cols].add(v)
                if c + 1 < cols:
                    adj[v].add(v + 1)
                    adj[v + 1].add(v)
        return adj
    n = size
    adj = {i: set() for i in range(n)}
    def link(a, b):
        adj[a].add(b)
        adj[b].add(a)
    if kind == "path":
        for i in range(n - 1):
            link(i, i + 1)
    elif kind == "cycle":
        for i in range(n):
            link(i, (i + 1) % n)
    elif kind == "star":
        for i in range(1, n):
            link(0, i)
    elif kind == "complete":
        for i, j in combinations(range(n), 2):
            link(i, j)
    else:
        raise ValueError(kind)
    return adj


def embedding_valid(logical_edges, embedding, adj):
    """Check chains are connected, disjoint, and realise every edge."""
    used = set()
    for chain in embedding.values():
        chain = set(chain)
        if not chain or used & chain:
            return False
        used |= chain
        seen = {next(iter(chain))}
        stack = list(seen)
        while stack:
            v = stack.pop()
            for w in adj[v] & chain - seen:
                seen.add(w)
                stack.append(w)
        if seen != chain:
            return False
    for (i, j) in logical_edges:
        ci, cj = set(embedding[i]), set(embedding[j])
        if not any(w in cj for v in ci for w in adj[v]):
            return False
    return True


def _chains(adj, allowed, touch_sets, max_size):
    """Yield connected chains within `allowed` (size <= max_size) that are
    adjacent to every chain in touch_sets, smallest first (lazily, by
    exact size, so a search that succeeds with short chains never
    enumerates long ones).

    Each chain is generated once, seeded at its minimum element, by
    include/exclude branching on the frontier; branches that can no
    longer reach a required neighbour chain are pruned.
    """
    allowed = set(allowed)
    must_hit = []
    for t in touch_sets:
        hit = set()
        for q in t:
            hit |= adj[q]
        must_hit.append(hit & allowed)
    if any(not hit for hit in must_hit):
        return
    for target in range(1, max_size + 1):
        for seed in sorted(allowed):
            universe = {v for v in allowed if v >= seed}
            stack = [({seed}, (adj[seed] & universe) - {seed}, set())]
            while stack:
                chain, candidates, excluded = stack.pop()
                if len(chain) == target:
                    if all(chain & hit for hit in must_hit):
                        yield frozenset(chain)
                    continue
                # vertices still reachable without crossing excluded ones
                reach = set(chain)
                frontier = list(chain)
                while frontier:
                    v = frontier.pop()
                    for w in adj[v] & universe - excluded - reach:
                        reach.add(w)
                        frontier.append(w)
                if len(reach) < target:
                    continue
                if any(not (reach & hit) for hit in must_hit):
                    continue
                if not candidates:
                    continue
                w = min(candidates)
                rest = candidates - {w}
                stack.append((chain, rest, excluded | {w}))
                stack.append((chain | {w},
                              rest | ((adj[w] & universe) - chain
                                      - excluded - {w}),
                              excluded))


def can_embed(n_logical, logical_edges, adj, qubit_budget=None,
              max_chain=None):
    """Exact minor-embedding search; returns {var: frozenset(chain)} or None.

    Backtracking over logical variables, always placing next a variable
    with the most already-placed neighbours, trying connected chains
    (smallest first) disjoint from those placed and adjacent to the
    chains of placed neighbours.
    """
    edges = [(min(i, j), max(i, j)) for i, j in logical_edges]
    neighbours = {i: set() for i in range(n_logical)}
    for i, j in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)
    budget = len(adj) if qubit_budget is None else qubit_budget
    chain_cap = len(adj) if max_chain is None else max_chain
    placed = {}

    def search(used):
        if len(placed) == n_logical:
            return dict(placed)
        remaining = [v for v in range(n_logical) if v not in placed]
        v = max(remaining,
                key=lambda u: (sum(1 for w in neighbours[u] if w in placed),
                               len(neighbours[u]), -u))
        touch = [placed[u] for u in neighbours[v] if u in placed]
        room = budget - len(used) - (len(remaining) - 1)
        if room < 1:
            return None
        allowed = set(adj) - set(used)
        for chain in _chains(adj, allowed, touch, min(chain_cap, room)):
            placed[v] = chain
            got = search(used | chain)
            if got is not None:
                return got
            del placed[v]
        return None

    return search(frozenset())


def min_qubits(n_logical, logical_edges, adj, max_chain=None):
    """Smallest qubit budget admitting an embedding, or None."""
    for budget in range(n_logical, len(adj) + 1):
        if can_embed(n_logical, logical_edges, adj,
                     qubit_budget=budget, max_chain=max_chain) is not None:
            return budget
    return None


# --------------------------------------------------------------------------
# Refinement after the warm start
# --------------------------------------------------------------------------

def block_coordinate_refine(h, J, partition, x, rounds=1):
    """Re-solve each block exactly with all other variables fixed at x.

    This is exact block coordinate descent on the true energy, so the
    energy never increases.  Returns (x, energies after each round).
    """
    edges = _edges(J)
    x = list(x)
    history = []
    for _ in range(rounds):
        for part in partition:
            part = list(part)
            best = None
            for bits in all_assignments(len(part)):
                cand = list(x)
                for v, b in zip(part, bits):
                    cand[v] = b
                e = energy(h, edges, tuple(cand))
                if best is None or e < best[0]:
                    best = (e, cand)
            x = best[1]
        history.append(energy(h, edges, tuple(x)))
    return tuple(x), history


def local_flip_refine(h, J, x):
    """Greedy single-bit flips until a 1-flip local optimum."""
    x = list(x)
    improved = True
    while improved:
        improved = False
        base = energy(h, J, tuple(x))
        for i in range(len(x)):
            cand = list(x)
            cand[i] ^= 1
            if energy(h, J, tuple(cand)) < base:
                x = cand
                improved = True
                break
    return tuple(x)
