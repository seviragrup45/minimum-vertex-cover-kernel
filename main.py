"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Approach
--------
For every graph the vertices are held as Python-int bitmasks.  Isolated
vertices never belong to a cover, so they are dropped, and each connected
component is solved on its own:

* A bipartite component is answered directly by Koenig's theorem: the
  minimum vertex cover equals a maximum matching (Kuhn's augmenting-path
  algorithm, more than fast enough at N <= 40).
* Any other component is solved as a maximum independent set (the cover is
  the complement) with a bitmask branch-and-bound: isolated vertices and
  leaves are taken immediately (a leaf is in some maximum independent set;
  leaves with distinct neighbours are taken in one batch), otherwise the
  search branches on a vertex of maximum degree.  A greedy independent set
  seeds the incumbent, and branches are pruned by the trivial bound plus,
  when close, a greedy clique-cover bound (an independent set takes at most
  one vertex from each clique of the cover).

Input/output: if a ``.in`` file exists in ``/input`` the batch is read from
it and answers are written to ``/output/<id>.out``; otherwise the batch is
read from stdin and answers are written to stdout.  One integer per line.
"""

import os
import sys

sys.setrecursionlimit(10000)


def greedy_independent(adj, mask):
    """Size of a greedy independent set: repeatedly take a vertex of
    minimum degree and delete it together with its neighbours."""
    size = 0
    while mask:
        best_v = -1
        best_d = 100
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
            m ^= b
        size += 1
        mask &= ~(adj[best_v] | (1 << best_v))
    return size


def clique_cover_bound(adj, mask, limit):
    """Upper bound on the independence number of ``mask``: the number of
    cliques in a greedy clique cover (an independent set takes at most one
    vertex from each clique).  Cliques are grown by intersecting the
    candidate mask with the neighbourhood of each chosen vertex.  The
    count stops as soon as it passes ``limit``: past that point the exact
    bound no longer matters, only that it cannot prune."""
    cliques = 0
    rem = mask
    while rem:
        cliques += 1
        if cliques > limit:
            return cliques
        cand = rem
        while cand:
            b = cand & -cand
            rem ^= b
            cand &= adj[b.bit_length() - 1]
    return cliques


def max_independent(adj, mask):
    """Exact independence number of the subgraph induced by ``mask``."""
    best = greedy_independent(adj, mask)

    def search(mask, cur):
        nonlocal best
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            # One scan: collect isolated vertices and leaves, and track a
            # vertex of maximum degree.
            isolated = 0
            leaf_mask = 0
            leaf_nbs = 0
            branch_v = -1
            branch_d = -1
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                nb = adj[v] & mask
                d = nb.bit_count()
                if d == 0:
                    isolated |= b
                elif d == 1:
                    leaf_mask |= b
                    leaf_nbs |= nb
                elif d > branch_d:
                    branch_d = d
                    branch_v = v
                m ^= b
            if isolated:
                cur += isolated.bit_count()
                mask ^= isolated
                continue
            if leaf_mask:
                # Some maximum independent set contains any given leaf.
                # When the leaves have distinct neighbours and no leaf is
                # another leaf's neighbour, one maximum independent set
                # contains all of them at once, so take them in a batch;
                # otherwise take a single leaf.  Taking a leaf deletes it
                # and its only neighbour.
                if (not leaf_mask & leaf_nbs
                        and leaf_nbs.bit_count() == leaf_mask.bit_count()):
                    cur += leaf_mask.bit_count()
                    mask &= ~(leaf_mask | leaf_nbs)
                else:
                    b = leaf_mask & -leaf_mask
                    cur += 1
                    mask &= ~((adj[b.bit_length() - 1] & mask) | b)
                continue
            break

        # Prune: even taking every remaining vertex cannot beat `best`.
        # When the branch is close, the stronger clique-cover bound is
        # worth its cost (benchmarked threshold).
        room = cur + mask.bit_count()
        if room <= best:
            return
        if room - best <= 14 and cur + clique_cover_bound(adj, mask, best - cur) <= best:
            return

        bit = 1 << branch_v
        # Exclude the maximum-degree vertex first (it is rarely in an
        # optimal independent set), then include it.
        search(mask ^ bit, cur)
        search(mask & ~(adj[branch_v] | bit), cur + 1)

    search(mask, 0)
    return best


def bipartite_cover(adj, comp):
    """Minimum vertex cover of ``comp`` if it is bipartite (Koenig:
    size of a maximum matching), else None."""
    # Two-colour the component with bitmask frontier expansion.
    start = comp & -comp
    colour = [start, 0]
    seen = start
    frontier = start
    side = 0
    while frontier:
        nxt = 0
        f = frontier
        while f:
            b = f & -f
            nxt |= adj[b.bit_length() - 1]
            f ^= b
        nxt &= comp
        if nxt & colour[side]:
            return None
        nxt &= ~seen
        colour[1 - side] |= nxt
        seen |= nxt
        frontier = nxt
        side = 1 - side

    left, right = colour
    if left.bit_count() > right.bit_count():
        left, right = right, left

    # Kuhn's algorithm: augmenting paths from each left vertex.
    match_r = {}

    def augment(v, visited):
        nb = adj[v] & right
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if u in visited:
                continue
            visited.add(u)
            w = match_r.get(u, -1)
            if w < 0 or augment(w, visited):
                match_r[u] = v
                return True
        return False

    # Augment from the lowest-degree left vertices first: they are the
    # hardest to match, so settling them early leaves fewer failed
    # augmenting-path searches for the rest.
    order = []
    m = left
    while m:
        b = m & -m
        v = b.bit_length() - 1
        order.append(((adj[v] & right).bit_count(), v))
        m ^= b
    order.sort()
    matching = 0
    for _, v in order:
        if augment(v, set()):
            matching += 1
    return matching


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph."""
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    while active:
        # Extract one connected component by frontier expansion.
        comp = active & -active
        frontier = comp
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            nxt &= active & ~comp
            comp |= nxt
            frontier = nxt
        active ^= comp

        cover = bipartite_cover(adj, comp)
        if cover is None:
            cover = comp.bit_count() - max_independent(adj, comp)
        total += cover
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    in_path = None
    try:
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_path = "/input/" + name
                break
    except OSError:
        in_path = None
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_path = "/output/" + os.path.basename(in_path)[:-3] + ".out"
        with open(out_path, "wb") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.buffer.write(solve(data))


if __name__ == "__main__":
    main()
