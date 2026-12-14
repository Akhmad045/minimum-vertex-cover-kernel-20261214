"""Exact minimum vertex cover size for batches of up to 64 graphs (N <= 40).

Least-CPU exact kernel:
- bitmask adjacency, component decomposition;
- degree-0 / degree-1 reductions (a leaf's neighbour is in some optimum);
- decision branch-and-bound on a maximum-degree vertex
  (take it, or take all of its neighbours) pruned by a maximal-matching
  lower bound, with memoised exact answers per alive-set;
- dense components flip to maximum independent set via a Tomita-style
  colouring branch-and-bound on the complement graph, where the
  independent set is small.
Reads the only file in /input, writes answers to /output/<id>.out.
"""
import os
import sys
sys.setrecursionlimit(10000)


def components(adj, alive):
    comps = []
    rest = alive
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
            comp |= frontier
        comps.append(comp)
        rest &= ~comp
    return comps


def matching_lb(adj, alive):
    """Size of a greedy maximal matching: a lower bound on the cover."""
    used = 0
    cnt = 0
    m = alive
    while m:
        b = m & -m
        m ^= b
        if b & used:
            continue
        v = b.bit_length() - 1
        nb = adj[v] & alive & ~used
        if nb:
            used |= b | (nb & -nb)
            cnt += 1
    return cnt


def greedy_ub(adj, alive):
    """Greedy max-degree cover size: an upper bound."""
    cnt = 0
    m = alive
    while True:
        best_v, best_d = -1, 0
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            d = (adj[v] & m).bit_count()
            if d > best_d:
                best_d, best_v = d, v
            mm ^= b
        if best_d == 0:
            return cnt
        cnt += 1
        m &= ~(1 << best_v)


class Solver:
    def __init__(self, adj):
        self.adj = adj
        self.memo = {}

    def solve(self, alive):
        """Exact minimum vertex cover size of the induced subgraph."""
        adj = self.adj
        # reductions: isolated vertices drop out, leaf -> take neighbour
        taken = 0
        while True:
            changed = False
            m = alive
            while m:
                b = m & -m
                m ^= b
                if not b & alive:
                    continue
                v = b.bit_length() - 1
                nb = adj[v] & alive
                if not nb:
                    alive ^= b
                    changed = True
                elif nb & (nb - 1) == 0:
                    taken += 1
                    alive &= ~nb & ~b
                    changed = True
            if not changed:
                break
        if not alive:
            return taken
        hit = self.memo.get(alive)
        if hit is not None:
            return taken + hit
        comps = components(adj, alive)
        if len(comps) > 1:
            ans = sum(self.solve(c) for c in comps)
            self.memo[alive] = ans
            return taken + ans
        n = alive.bit_count()
        degsum = 0
        m = alive
        while m:
            b = m & -m
            degsum += (adj[b.bit_length() - 1] & alive).bit_count()
            m ^= b
        if degsum == n * (n - 1):  # complete graph
            self.memo[alive] = n - 1
            return taken + n - 1
        if degsum * 2 >= 5 * n:  # avg degree >= 2.5: MIS side is smaller
            ans = n - self.max_independent(alive)
            self.memo[alive] = ans
            return taken + ans
        lb = matching_lb(adj, alive)
        ub = greedy_ub(adj, alive)
        ans = ub
        for k in range(lb, ub):
            if self.can_cover(alive, k):
                ans = k
                break
        self.memo[alive] = ans
        return taken + ans

    def can_cover(self, alive, k):
        """Decision: cover of size <= k?  Assumes min degree >= 2 inputs
        are re-reduced here so branches stay small."""
        adj = self.adj
        while True:
            if k < 0:
                return False
            # reductions
            reduced = False
            m = alive
            while m:
                b = m & -m
                v = b.bit_length() - 1
                if b & alive:
                    nb = adj[v] & alive
                    if not nb:
                        alive ^= b
                        reduced = True
                    elif nb & (nb - 1) == 0:
                        k -= 1
                        alive &= ~nb & ~b
                        reduced = True
                m ^= b
            if not alive:
                return k >= 0
            if not reduced:
                break
        if k <= 0:
            return False
        comps = components(adj, alive)
        if len(comps) > 1:
            # exact per component (memoised); sizes are smaller here
            return sum(self.solve(c) for c in comps) <= k
        if matching_lb(adj, alive) > k:
            return False
        # branch on a maximum-degree vertex
        best_v, best_d, best_nb = -1, -1, 0
        m = alive
        while m:
            b = m & -m
            v = b.bit_length() - 1
            nb = adj[v] & alive
            d = nb.bit_count()
            if d > best_d:
                best_d, best_v, best_nb = d, v, nb
            m ^= b
        # take v
        if self.can_cover(alive & ~(1 << best_v), k - 1):
            return True
        # leave v out: every neighbour must be taken
        return self.can_cover(alive & ~best_nb & ~(1 << best_v), k - best_d)

    def max_independent(self, alive):
        """Tomita MCQ on the complement graph (max clique there),
        bitset colouring, greedy independent set as the opening bound."""
        adj = self.adj
        # greedy MIS seed: repeatedly take a minimum-degree vertex
        rest, seed = alive, 0
        while rest:
            best_v, best_d = -1, 99
            m = rest
            while m:
                b = m & -m
                v = b.bit_length() - 1
                d = (adj[v] & rest).bit_count()
                if d < best_d:
                    best_d, best_v = d, v
                m ^= b
            seed += 1
            rest &= ~adj[best_v] & ~(1 << best_v)
        cadj = [0] * 40
        m = alive
        while m:
            b = m & -m
            v = b.bit_length() - 1
            cadj[v] = alive & ~adj[v] & ~b
            m ^= b
        best = [seed]

        def expand(P, depth):
            # greedy colouring of the complement graph over bitset P
            order, bounds = [], []
            uncoloured, colour = P, 0
            while uncoloured:
                colour += 1
                avail = uncoloured
                while avail:
                    b = avail & -avail
                    v = b.bit_length() - 1
                    order.append(v)
                    bounds.append(colour)
                    uncoloured ^= b
                    avail &= ~b & ~cadj[v]
            prefix = P
            for i in range(len(order) - 1, -1, -1):
                if depth + bounds[i] <= best[0]:
                    return
                v = order[i]
                prefix &= ~(1 << v)
                new_p = prefix & cadj[v]
                if new_p:
                    expand(new_p, depth + 1)
                elif depth + 1 > best[0]:
                    best[0] = depth + 1

        expand(alive, 0)
        return best[0]


def answer_graph(adj, n):
    alive = 0
    for v in range(n):
        if adj[v]:
            alive |= 1 << v
    if not alive:
        return 0
    return Solver(adj).solve(alive)


def main():
    names = os.listdir("/input")
    name = names[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n, m = nums[pos], nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u, v = nums[pos], nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(answer_graph(adj, n)))
    os.makedirs("/output", exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
