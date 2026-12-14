import os

BITS = [1 << i for i in range(40)]


def greedy_alpha(adj, P):
    """Greedy independent set, dynamically lowest degree first."""
    cnt = 0
    while P:
        best_v = -1
        best_d = 100
        q = P
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            q ^= lsb
            d = (adj[v] & P).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d <= 1:
                    break
        cnt += 1
        P &= ~adj[best_v]
        P &= ~BITS[best_v]
    return cnt


def alpha_mcq(adj, P, best):
    """Exact alpha via Tomita-style MCQ on the complement graph.

    A greedy clique cover of G (colouring of the complement) bounds the
    independent set still reachable; vertices are expanded in reverse
    cover order so the bound prunes whole suffixes.
    """
    cadj = [a | BITS[i] for i, a in enumerate(adj)]

    def expand(P, cur, adj=adj, cadj=cadj):
        nonlocal best
        verts = [0] * 40
        colors = [0] * 40
        k = 0
        un = P
        color = 0
        while un:
            color += 1
            cand = un
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                verts[k] = v
                colors[k] = color
                k += 1
                un ^= lsb
                cand &= adj[v] & un
        rem = P
        for i in range(k - 1, -1, -1):
            if cur + colors[i] <= best:
                return
            v = verts[i]
            new_p = rem & ~cadj[v]
            if new_p:
                expand(new_p, cur + 1)
            elif cur + 1 > best:
                best = cur + 1
            rem &= ~BITS[v]

    expand(P, 0)
    return best


def alpha_sparse(adj0, P0, best):
    """Exact alpha via branch-and-reduce for sparse components.

    Reductions: degree<=1 vertices are taken; a degree-2 vertex whose
    neighbours are adjacent is taken; otherwise degree-2 folding merges
    its two neighbours into it (alpha grows by one).  Branching is on a
    maximum-degree vertex, include-branch first, exclude-branch as tail.
    """

    def expand(adj, P, cur):
        nonlocal best
        while True:
            while P:
                red = None
                max_v = -1
                max_d = -1
                q = P
                while q:
                    lsb = q & -q
                    v = lsb.bit_length() - 1
                    q ^= lsb
                    nb = adj[v] & P
                    d = nb.bit_count()
                    if d <= 1:
                        red = (0, lsb | nb)
                        break
                    if d == 2:
                        a = (nb & -nb).bit_length() - 1
                        b = (nb & (nb - 1)).bit_length() - 1
                        if adj[a] & BITS[b]:
                            red = (0, lsb | nb)
                        else:
                            red = (1, v, a, b)
                        break
                    if d > max_d:
                        max_d = d
                        max_v = v
                if red is None:
                    break
                if red[0] == 0:
                    cur += 1
                    P &= ~red[1]
                else:
                    _, v, a, b = red
                    adj = list(adj)
                    keep = P & ~(BITS[v] | BITS[a] | BITS[b])
                    upd = (adj[a] | adj[b]) & keep
                    new_nb = upd
                    while upd:
                        lsb = upd & -upd
                        x = lsb.bit_length() - 1
                        upd ^= lsb
                        adj[x] = (adj[x] & ~(BITS[a] | BITS[b])) | BITS[v]
                    adj[v] = new_nb
                    adj[a] = 0
                    adj[b] = 0
                    P &= ~(BITS[a] | BITS[b])
                    cur += 1
            if not P:
                if cur > best:
                    best = cur
                return
            if cur + P.bit_count() <= best:
                return
            v = max_v
            expand(adj, P & ~BITS[v] & ~adj[v], cur + 1)
            P &= ~BITS[v]
            if cur + P.bit_count() <= best:
                return

    expand(adj0, P0, 0)
    return best


def matching_size(adj, left, right_mask):
    """Maximum bipartite matching (Hopcroft-Karp layering, DFS augment)."""
    index = {}
    r = right_mask
    i = 0
    while r:
        lsb = r & -r
        index[lsb.bit_length() - 1] = i
        i += 1
        r ^= lsb
    nbrs = []
    for v in left:
        lst = []
        nb = adj[v] & right_mask
        while nb:
            lsb = nb & -nb
            lst.append(index[lsb.bit_length() - 1])
            nb ^= lsb
        nbrs.append(lst)
    pair_u = [-1] * len(left)
    pair_v = [-1] * i
    dist = [0] * len(left)
    matching = 0
    INF = 10 ** 9

    def dfs(u):
        for w in nbrs[u]:
            pu = pair_v[w]
            if pu < 0 or (dist[pu] == dist[u] + 1 and dfs(pu)):
                pair_u[u] = w
                pair_v[w] = u
                return True
        dist[u] = INF
        return False

    while True:
        queue = []
        for u in range(len(left)):
            if pair_u[u] < 0:
                dist[u] = 0
                queue.append(u)
            else:
                dist[u] = INF
        found = False
        head = 0
        while head < len(queue):
            u = queue[head]
            head += 1
            for w in nbrs[u]:
                pu = pair_v[w]
                if pu < 0:
                    found = True
                elif dist[pu] == INF:
                    dist[pu] = dist[u] + 1
                    queue.append(pu)
        if not found:
            return matching
        for u in range(len(left)):
            if pair_u[u] < 0 and dfs(u):
                matching += 1


def solve_graph(n, adj):
    """Minimum vertex cover size of one graph (adj = bitmask rows)."""
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= BITS[v]
    tau = 0
    while remaining:
        # One BFS: extract a component and two-colour it on the way.
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        color_sets = [seed, 0]
        cur_color = 0
        bipartite = True
        while frontier:
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                nxt |= adj[lsb.bit_length() - 1]
                f ^= lsb
            if bipartite and nxt & color_sets[cur_color]:
                bipartite = False
            cur_color ^= 1
            frontier = nxt & remaining & ~comp
            if bipartite:
                color_sets[cur_color] |= frontier
            comp |= frontier
        remaining &= ~comp
        cn = comp.bit_count()
        if cn == 2:
            tau += 1
            continue
        if bipartite:
            c0, c1 = color_sets
            if c0.bit_count() > c1.bit_count():
                c0, c1 = c1, c0
            left = []
            q = c0
            while q:
                lsb = q & -q
                left.append(lsb.bit_length() - 1)
                q ^= lsb
            # Koenig: tau = maximum matching size on bipartite graphs.
            tau += matching_size(adj, left, c1)
            continue
        deg_sum = 0
        q = comp
        while q:
            lsb = q & -q
            deg_sum += (adj[lsb.bit_length() - 1] & comp).bit_count()
            q ^= lsb
        best = greedy_alpha(adj, comp)
        if deg_sum <= 4.2 * cn:
            alpha = alpha_sparse(adj, comp, best)
        else:
            alpha = alpha_mcq(adj, comp, best)
        tau += cn - alpha
    return tau


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        out_lines = []
        if nums:
            t = nums[0]
            p = 1
            for _ in range(t):
                n = nums[p]
                m = nums[p + 1]
                p += 2
                adj = [0] * n
                end = p + 2 * m
                for u, v in zip(nums[p:end:2], nums[p + 1:end:2]):
                    adj[u] |= BITS[v]
                    adj[v] |= BITS[u]
                p = end
                out_lines.append(str(solve_graph(n, adj)))
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write("\n".join(out_lines))
            if out_lines:
                fh.write("\n")


if __name__ == "__main__":
    main()
