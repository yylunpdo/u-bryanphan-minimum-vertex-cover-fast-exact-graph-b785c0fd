"""Exact minimum vertex cover for batches of small undirected graphs.

Reads one batch from /input/<id>.in and writes one integer per graph to
/output/<id>.out (falling back to stdin/stdout when /input is absent, which
only happens in local sample checks).

Method, per graph (N <= 40, so adjacency fits in a Python int bitmask):
minimum cover = N - maximum independent set (alpha).  Alpha is found by
  * leaf / isolated-vertex reductions (a leaf's parent is in some minimum
    cover; an isolated vertex is in every maximum independent set),
  * splitting into connected components,
  * Koenig's theorem (maximum matching) for sparse bipartite components,
  * otherwise a bit-parallel branch and bound for a maximum clique in the
    complement graph (BBMC style): greedy colouring of the complement
    (= partition into cliques of the original graph) gives the bound,
    seeded by two greedy independent sets.  Sparse components are first
    relabelled by increasing degree so the colouring picks low-degree
    vertices first.
Everything is deterministic and uses only the standard library.
"""

import os


def alpha_branch_and_bound(adj, cadj, mask, verts, deg):
    """Maximum independent set size of the induced subgraph on `mask`.

    adj/cadj are the (complement) adjacency bitmasks of the whole graph;
    verts lists the vertices of the component and deg their degrees inside
    it.  The search is a maximum-clique search on the complement.
    """
    order = sorted(verts, key=deg.__getitem__)
    best = [0]
    # Greedy independent sets, cheapest degree first and last, seed the bound.
    for seq in (order, order[::-1]):
        chosen = 0
        cnt = 0
        for v in seq:
            if adj[v] & chosen == 0:
                chosen |= 1 << v
                cnt += 1
        if cnt > best[0]:
            best[0] = cnt

    def expand(r, cand):
        # Greedy colouring of the complement: each colour class is a clique
        # of the original graph, grown by intersecting with adj[v].
        verts_c = []
        cols = []
        va = verts_c.append
        ca = cols.append
        color = 0
        p = cand
        while p:
            color += 1
            q = p
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                va(v)
                ca(color)
                p ^= lsb
                q &= adj[v]
        m = cand
        for i in range(len(verts_c) - 1, -1, -1):
            if r + cols[i] <= best[0]:
                return
            v = verts_c[i]
            new_cand = m & cadj[v]
            if new_cand:
                expand(r + 1, new_cand)
            elif r + 1 > best[0]:
                best[0] = r + 1
            m ^= 1 << v

    expand(0, mask)
    return best[0]


def bipartite_matching(adj, verts, comp):
    """Maximum matching size if the component is bipartite, else None."""
    n = len(adj)
    col = [-1] * n
    for s in verts:
        if col[s] >= 0:
            continue
        col[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            cv = col[v] ^ 1
            mm = adj[v] & comp
            while mm:
                lsb = mm & -mm
                u = lsb.bit_length() - 1
                mm ^= lsb
                if col[u] < 0:
                    col[u] = cv
                    stack.append(u)
                elif col[u] != cv:
                    return None
    left = [v for v in verts if col[v] == 0]
    right = [v for v in verts if col[v] == 1]
    if len(left) > len(right):
        left, right = right, left
    match_r = [-1] * n
    match_l = [-1] * n
    deg = {v: (adj[v] & comp).bit_count() for v in left}
    left.sort(key=deg.__getitem__)
    matched = 0
    # Greedy matching first; augmenting paths only for the rest.
    for u in left:
        mm = adj[u] & comp
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if match_r[v] < 0:
                match_r[v] = u
                match_l[u] = v
                matched += 1
                break
    seen = [0] * n
    stamp = [0]

    def augment(u):
        mm = adj[u] & comp
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if seen[v] == stamp[0]:
                continue
            seen[v] = stamp[0]
            if match_r[v] < 0 or augment(match_r[v]):
                match_r[v] = u
                match_l[u] = v
                return True
        return False

    for u in left:
        if match_l[u] < 0:
            stamp[0] += 1
            if augment(u):
                matched += 1
    return matched


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph."""
    if n == 0:
        return 0
    full = (1 << n) - 1
    deg = [a.bit_count() for a in adj]
    # Self-loops are excluded by the brief; handle them anyway by forcing
    # those vertices into the cover and solving the rest.
    forced = 0
    for v in range(n):
        if (adj[v] >> v) & 1:
            forced |= 1 << v
    if forced:
        rest = [v for v in range(n) if not (forced >> v) & 1]
        pos = {v: i for i, v in enumerate(rest)}
        sub = [0] * len(rest)
        for i, v in enumerate(rest):
            mask = 0
            mm = adj[v] & ~forced & ~(1 << v)
            while mm:
                lsb = mm & -mm
                mask |= 1 << pos[lsb.bit_length() - 1]
                mm ^= lsb
            sub[i] = mask
        return forced.bit_count() + solve_graph(len(rest), sub)

    avg_deg = sum(deg) / n
    if min(deg) > 1 and avg_deg > 8:
        # Dense enough that reductions/components rarely pay for themselves.
        cadj = [full ^ a ^ (1 << v) for v, a in enumerate(adj)]
        return n - alpha_branch_and_bound(adj, cadj, full, list(range(n)), deg)

    alive = full
    alpha = 0
    if min(deg) <= 1:
        # Leaf/isolated reductions with a work queue.
        d = deg[:]
        queue = [v for v in range(n) if d[v] <= 1]
        qi = 0
        while qi < len(queue):
            v = queue[qi]
            qi += 1
            if not (alive >> v) & 1:
                continue
            if d[v] == 0:
                alpha += 1
                alive ^= 1 << v
            elif d[v] == 1:
                nb = adj[v] & alive
                parent = (nb & -nb).bit_length() - 1
                alpha += 1  # the leaf joins the independent set
                for x in (v, parent):
                    if (alive >> x) & 1:
                        alive ^= 1 << x
                        mm = adj[x] & alive
                        while mm:
                            lsb = mm & -mm
                            u = lsb.bit_length() - 1
                            mm ^= lsb
                            d[u] -= 1
                            if d[u] <= 1:
                                queue.append(u)
        if not alive:
            return n - alpha

    cadj = [full ^ a ^ (1 << v) for v, a in enumerate(adj)]
    rem = alive
    while rem:
        # One connected component, by bitmask frontier expansion.
        lsb = rem & -rem
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            fm = frontier
            while fm:
                b = fm & -fm
                nb |= adj[b.bit_length() - 1]
                fm ^= b
            frontier = nb & rem & ~comp
            comp |= frontier
        rem &= ~comp

        verts = []
        mm = comp
        while mm:
            b = mm & -mm
            verts.append(b.bit_length() - 1)
            mm ^= b
        degl = [0] * n
        deg_sum = 0
        for v in verts:
            degl[v] = (adj[v] & comp).bit_count()
            deg_sum += degl[v]
        comp_avg = deg_sum / len(verts)

        if len(verts) >= 6 and comp_avg <= 6:
            matching = bipartite_matching(adj, verts, comp)
            if matching is not None:
                alpha += len(verts) - matching
                continue

        if len(verts) >= 12 and comp_avg <= 8 and len({degl[v] for v in verts}) > 1:
            # Relabel by increasing degree: the colouring then meets
            # low-degree vertices first, which tightens its bound.
            order = sorted(verts, key=degl.__getitem__)
            pos = [-1] * n
            for i, v in enumerate(order):
                pos[v] = i
            size = len(verts)
            ladj = [0] * size
            ldeg = [0] * size
            for i, v in enumerate(order):
                mask = 0
                mm = adj[v] & comp
                while mm:
                    b = mm & -mm
                    mask |= 1 << pos[b.bit_length() - 1]
                    mm ^= b
                ladj[i] = mask
                ldeg[i] = degl[v]
            lfull = (1 << size) - 1
            lcadj = [lfull ^ a ^ (1 << i) for i, a in enumerate(ladj)]
            alpha += alpha_branch_and_bound(
                ladj, lcadj, lfull, list(range(size)), ldeg
            )
        else:
            alpha += alpha_branch_and_bound(adj, cadj, comp, verts, degl)
    return n - alpha


def solve_batch(data):
    ints = list(map(int, data.split()))
    if not ints:
        return b""
    t = ints[0]
    i = 1
    out = []
    for _ in range(t):
        n = ints[i]
        m = ints[i + 1]
        i += 2
        adj = [0] * n
        bit = [1 << v for v in range(n)]
        # Strided slices pair up the edge endpoints without index arithmetic;
        # duplicate or reversed edges simply OR the same bits again.
        for u, v in zip(ints[i : i + 2 * m : 2], ints[i + 1 : i + 2 * m : 2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        i += 2 * m
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        result = solve_batch(data)
        with open("/output/" + name[:-3] + ".out", "wb") as f:
            f.write(result)
    else:
        chunks = []
        while True:
            chunk = os.read(0, 1 << 20)
            if not chunk:
                break
            chunks.append(chunk)
        os.write(1, solve_batch(b"".join(chunks)))


if __name__ == "__main__":
    main()
