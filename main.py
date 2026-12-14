"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Minimum vertex cover size = N - (maximum independent set size), so each
connected component is solved as a maximum independent set problem with a
bitmask branch-and-bound in the style of Tomita's MCQ max-clique solver,
applied to the complement graph:

* A greedy colouring of the complement partitions the candidates into
  cliques of the original graph.  The number of colour classes is an upper
  bound on any independent set inside the candidates, which prunes the
  search hard.  With bitmask integers each colour class is extracted by
  repeatedly intersecting the available set with a neighbourhood mask.
* Two greedy independent sets (reverse colour order, and lowest degree
  first) give a strong incumbent before branching, so many components are
  proved optimal by the root colouring bound alone.
* Sparse components are first tested for bipartiteness; for those, Koenig's
  theorem reduces the cover to a maximum matching, which is exact and
  essentially instant (forests and sparse bipartite graphs included).

Everything is deterministic, standard library only, no network.

I/O contract (grading): read the only ``/input/<id>.in`` file and write
``/output/<id>.out`` with one integer per line (the exact minimum vertex
cover size of each graph, in input order).  When ``/input`` is absent the
program falls back to stdin/stdout, which is handy for local checking.
"""

import os
import sys


def colour_sort(adj, cand):
    """Greedily colour the complement of the graph induced by ``cand``.

    Returns (order, starts): the vertices of ``cand`` listed colour class
    by colour class, where ``starts[c]`` is the index in ``order`` at which
    class ``c + 1`` begins.  Each class is a clique in the original graph,
    so an independent set contains at most one vertex per class, and the
    vertices in the first ``c`` classes contain no independent set larger
    than ``c`` -- that is the pruning bound.
    """
    order = [0] * cand.bit_count()
    starts = []
    idx = 0
    uncoloured = cand
    while uncoloured:
        starts.append(idx)
        avail = uncoloured
        while avail:
            # Highest-numbered available vertex first; this ordering gave
            # consistently tighter bounds in practice than lowest-first.
            v = avail.bit_length() - 1
            order[idx] = v
            idx += 1
            uncoloured ^= 1 << v
            # Only neighbours of v can still join its clique (colour class
            # of the complement); intersecting also drops v itself.
            avail &= adj[v]
    return order, starts


def greedy_independent(adj, order):
    """An independent set (as a bitmask) from scanning ``order`` greedily."""
    blocked = 0
    taken = 0
    for v in order:
        bit = 1 << v
        if not blocked & bit:
            taken |= bit
            blocked |= adj[v] | bit
    return taken



def max_independent(adj, cand, order, starts, best):
    """Branch-and-bound maximum independent set inside ``cand``.

    ``order``/``starts`` come from colour_sort(adj, cand) and ``best`` is
    the incumbent size.  Vertices are tried from the highest colour class
    down; including a vertex deletes it and its neighbours, excluding it
    just deletes it, and the colour bound prunes whole suffixes.
    """

    colour = colour_sort

    def expand(depth, pool, order, starts):
        nonlocal best
        # Walk vertices from the highest colour class down, tracking which
        # class the current vertex belongs to for the pruning bound.
        ci = len(starts) - 1
        in_class = len(order) - starts[ci]
        for v in reversed(order):
            if depth + ci + 1 <= best:
                return
            bit = 1 << v
            rest = pool & ~(adj[v] | bit)
            if rest:
                rest_size = rest.bit_count()
                if depth + 1 + rest_size > best:
                    sub_order, sub_starts = colour(adj, rest)
                    bound = len(sub_starts)
                    if depth + 1 + bound > best:
                        if bound == rest_size:
                            # Every colour class is a singleton, so
                            # ``rest`` itself is independent.
                            best = depth + 1 + bound
                        else:
                            expand(depth + 1, rest, sub_order, sub_starts)
            elif depth + 1 > best:
                best = depth + 1
            pool ^= bit
            in_class -= 1
            if not in_class and ci:
                ci -= 1
                in_class = starts[ci + 1] - starts[ci]

    expand(0, cand, order, starts)
    return best


def bipartite_cover(adj, comp):
    """Exact cover size if the component is bipartite, else None.

    Two-colours the component with bitmask frontiers, then finds a maximum
    matching (Kuhn's algorithm) on the smaller colour class; by Koenig's
    theorem its size is the minimum vertex cover size.
    """
    colour_masks = [0, 0]
    seen = 0
    frontier = comp & -comp
    side = 0
    while frontier:
        # Any edge inside the frontier is an odd cycle.
        f = frontier
        while f:
            lsb = f & -f
            if adj[lsb.bit_length() - 1] & frontier:
                return None
            f ^= lsb
        colour_masks[side] |= frontier
        seen |= frontier
        nxt = 0
        f = frontier
        while f:
            lsb = f & -f
            nxt |= adj[lsb.bit_length() - 1]
            f ^= lsb
        frontier = nxt & comp & ~seen
        side ^= 1
        if not frontier and seen != comp:
            frontier = comp & ~seen
            frontier &= -frontier
            side = 0
    left_mask, right_mask = colour_masks
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    # Adjacency lists from the smaller side only.
    neighbours = {}
    m = left_mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        lst = []
        nb = adj[v] & right_mask
        while nb:
            b = nb & -nb
            lst.append(b.bit_length() - 1)
            nb ^= b
        neighbours[v] = lst
        m ^= lsb
    match_right = [-1] * 64
    seen_stamp = [0] * 64
    stamp = 0

    def augment(u):
        for w in neighbours[u]:
            if seen_stamp[w] == stamp:
                continue
            seen_stamp[w] = stamp
            if match_right[w] < 0 or augment(match_right[w]):
                match_right[w] = u
                return True
        return False

    matching = 0
    for u in neighbours:
        stamp += 1
        if augment(u):
            matching += 1
    return matching


def component_cover(adj, comp):
    """Exact minimum vertex cover size of one connected component."""
    vertices = []
    m = comp
    while m:
        lsb = m & -m
        vertices.append(lsb.bit_length() - 1)
        m ^= lsb
    k = len(vertices)
    if k == 1:
        return 0
    if k == 2:
        return 1
    edge_ends = 0
    for v in vertices:
        edge_ends += adj[v].bit_count()
        if edge_ends > 6 * k:
            break
    # Sparse components are often bipartite (forests, sparse bipartite
    # batches); Koenig's theorem then finishes them immediately.  Dense
    # bipartite graphs are already easy for the colouring bound below.
    if edge_ends <= 6 * k:
        cover = bipartite_cover(adj, comp)
        if cover is not None:
            return cover
    order, starts = colour_sort(adj, comp)
    bound = len(starts)
    # Incumbents: reverse colour order first (free), then lowest degree
    # first if that did not already meet the bound.
    best = greedy_independent(adj, reversed(order)).bit_count()
    if best < bound:
        by_degree = [v for _, v in sorted((adj[v].bit_count(), v)
                                           for v in vertices)]
        cand = greedy_independent(adj, by_degree).bit_count()
        if cand > best:
            best = cand
        if best < bound:
            best = max_independent(adj, comp, order, starts, best)
    return k - best


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph given as bitmask rows."""
    remaining = 0
    for row in adj:
        remaining |= row
    total = 0
    while remaining:
        # Extract one connected component by frontier expansion.
        comp = remaining & -remaining
        frontier = comp
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nxt & remaining & ~comp
            comp |= frontier
        remaining ^= comp
        total += component_cover(adj, comp)
    return total


def solve(data):
    """Parse the whole input (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    answers = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        seg = nums[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
    return "\n".join(answers) + "\n"


def main():
    if os.path.isdir("/input"):
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
        if names:
            name = sorted(names)[0]
            with open(os.path.join("/input", name), "rb") as fh:
                result = solve(fh.read())
            os.makedirs("/output", exist_ok=True)
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
            return
    result = solve(sys.stdin.buffer.read())
    sys.stdout.write(result)


if __name__ == "__main__":
    main()
