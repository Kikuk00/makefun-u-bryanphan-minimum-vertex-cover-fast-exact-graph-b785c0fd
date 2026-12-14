import os
import sys

sys.setrecursionlimit(10000)

BIT = [1 << i for i in range(64)]
BIT2IDX = {1 << i: i for i in range(64)}


def greedy_lb(adj, P, orders):
    best = 0
    for order in orders:
        cnt = 0
        blocked = 0
        for v in order:
            bit = BIT[v]
            if P & bit and not blocked & bit:
                cnt += 1
                blocked |= adj[v] | bit
        if cnt > best:
            best = cnt
    return best


def max_matching(adj, left_mask, right_mask):
    match_r = {}
    lefts = []
    used_r = 0
    m = left_mask
    while m:
        b = m & -m
        m ^= b
        u = BIT2IDX[b]
        lefts.append(u)
        nb = adj[u] & right_mask & ~used_r
        if nb:
            rb = nb & -nb
            used_r |= rb
            match_r[BIT2IDX[rb]] = u
    matched_l = set(match_r.values())

    def aug(u, seen):
        nb = adj[u] & right_mask
        while nb:
            b = nb & -nb
            nb ^= b
            w = BIT2IDX[b]
            if w in seen:
                continue
            seen.add(w)
            if w not in match_r or aug(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    for u in lefts:
        if u not in matched_l:
            aug(u, set())
    return len(match_r)


def split_comps(adj, P):
    """Connected components of the induced subgraph on P, with a
    bipartition for each component that is bipartite."""
    comps = []
    rem = P
    while rem:
        seed = rem & -rem
        comp = seed
        frontier = seed
        seen = seed
        color_a = seed
        color_b = 0
        bip = True
        cur_a = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nb |= adj[BIT2IDX[b]]
            nb &= P
            if bip and nb & (color_a if cur_a else color_b):
                bip = False
            nxt = nb & ~seen
            seen |= nxt
            comp |= nxt
            if bip:
                if cur_a:
                    color_b |= nxt
                else:
                    color_a |= nxt
            frontier = nxt
            cur_a = not cur_a
        rem &= ~comp
        comps.append((comp, color_a if bip else 0, color_b if bip else 0, bip))
    return comps


def mcq(adj, cadj, P, best):
    """Maximum independent set size in the graph (adj masks) restricted
    to P, by branch and bound on the complement graph: a greedy
    partition of P into cliques of the original graph bounds how many
    more vertices an independent set can still take (Tomita-style
    colouring bound), and vertices are branched on in reverse
    colour order.  cadj[v] is v's non-neighbour mask inside the
    component, so P & cadj[v] is what remains after taking v."""
    best_box = [best]
    b2i = BIT2IDX
    bit = BIT

    def expand(P, cur):
        order = []
        colors = []
        order_append = order.append
        colors_append = colors.append
        Q = P
        k = 0
        while Q:
            k += 1
            C = Q
            while C:
                b = C & -C
                v = b2i[b]
                order_append(v)
                colors_append(k)
                Q ^= b
                C &= adj[v]
        for i in range(len(order) - 1, -1, -1):
            if cur + colors[i] <= best_box[0]:
                return
            v = order[i]
            new_p = P & cadj[v]
            if new_p:
                expand(new_p, cur + 1)
            elif cur + 1 > best_box[0]:
                best_box[0] = cur + 1
            P ^= bit[v]

    expand(P, 0)
    return best_box[0]


def solve_comp(adj, P, color_a, color_b, bip):
    pc = P.bit_count()
    if pc <= 1:
        return pc
    verts = []
    m = P
    while m:
        b = m & -m
        m ^= b
        v = BIT2IDX[b]
        verts.append(((adj[v] & P).bit_count(), v))
    verts.sort()
    if verts[-1][0] <= 2:
        # A connected component of maximum degree at most 2 is a path
        # or a cycle.
        return pc // 2 if verts[0][0] == 2 else (pc + 1) // 2
    asc = [v for _, v in verts]
    orders = [asc, asc[::-1], asc[::2] + asc[1::2], asc[::-2] + asc[-2::-2]]
    best = greedy_lb(adj, P, orders)
    if bip:
        # Koenig: alpha = |P| - size of a maximum matching.
        if color_a.bit_count() <= color_b.bit_count():
            return pc - max_matching(adj, color_a, color_b)
        return pc - max_matching(adj, color_b, color_a)
    if verts[0][0] <= 1 and pc >= 12:
        # Leaf reduction: some maximum independent set contains every
        # leaf whose neighbour is not itself a leaf (swap the neighbour
        # out for the leaf; several such leaves at once still works,
        # since they are pairwise non-adjacent and at least as many as
        # their neighbours).  Take them, drop them and their neighbours,
        # and repeat on what is left.
        added = 0
        rest = P
        first = True
        while rest:
            leaves = 0
            leaf_nb = 0
            if first:
                first = False
                for d, v in verts:
                    if d > 1:
                        break
                    leaves |= BIT[v]
                    leaf_nb |= adj[v] & rest
            else:
                m = rest
                while m:
                    b = m & -m
                    m ^= b
                    v = BIT2IDX[b]
                    nb = adj[v] & rest
                    if nb.bit_count() <= 1:
                        leaves |= b
                        leaf_nb |= nb
            if not leaves:
                break
            take = leaves & ~leaf_nb
            if take:
                nb_all = 0
                t = take
                while t:
                    b = t & -t
                    t ^= b
                    nb_all |= adj[BIT2IDX[b]]
                added += take.bit_count()
                rest &= ~(take | nb_all)
            else:
                # Every leaf is paired with another leaf: a disjoint
                # edge component.  Take one end of one such edge.
                b = leaves & -leaves
                added += 1
                rest &= ~(b | adj[BIT2IDX[b]])
        if added:
            if not rest:
                return added
            total = added
            for comp, color_a, color_b, bip2 in split_comps(adj, rest):
                total += solve_comp(adj, comp, color_a, color_b, bip2)
            return total
    if pc >= 12 and verts[-1][0] * 5 >= pc * 3 and verts[-2][0] * 2 <= verts[-1][0]:
        # One dominant hub vertex (a wheel, say): branch on it directly.
        # Taking it deletes its whole closed neighbourhood; leaving it
        # often leaves a much simpler graph.  The second-degree guard
        # keeps this away from dense symmetric graphs, where the
        # colouring bound below is already tight.
        v = verts[-1][1]
        closed = (adj[v] & P) | BIT[v]

        def solve_mask(mask):
            total = 0
            for comp, color_a, color_b, bip2 in split_comps(adj, mask):
                total += solve_comp(adj, comp, color_a, color_b, bip2)
            return total

        take_hub = 1 + solve_mask(P & ~closed)
        leave_hub = solve_mask(P ^ BIT[v])
        return take_hub if take_hub > leave_hub else leave_hub
    avg_deg = sum(d for d, _ in verts) / pc
    if avg_deg <= 8.5 and verts[-1][0] - verts[0][0] >= 4 and pc >= 20:
        # Relabel so low-degree vertices get low labels: the colouring
        # in mcq() picks low labels first, which then prefers the
        # high-degree vertices of the complement graph.
        pos = [0] * len(adj)
        for i, v in enumerate(asc):
            pos[v] = i
        bit_of = {BIT[v]: BIT[pos[v]] for v in asc}
        nadj = [0] * pc
        for i, v in enumerate(asc):
            mm = adj[v] & P
            nm = 0
            while mm:
                b = mm & -mm
                mm ^= b
                nm |= bit_of[b]
            nadj[i] = nm
        full = (1 << pc) - 1
        cadj = [full ^ nadj[v] ^ BIT[v] for v in range(pc)]
        return mcq(nadj, cadj, full, best)
    cadj = [0] * len(adj)
    for _, v in verts:
        cadj[v] = P ^ adj[v] ^ BIT[v]
    return mcq(adj, cadj, P, best)


def solve_graph(n, adj):
    total_alpha = 0
    for comp, color_a, color_b, bip in split_comps(adj, (1 << n) - 1):
        total_alpha += solve_comp(adj, comp, color_a, color_b, bip)
    return n - total_alpha


def parse_split(data):
    nums = list(map(int, data.split()))
    idx = 1
    graphs = []
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        seg = nums[idx:idx + 2 * m]
        idx += 2 * m
        it = iter(seg)
        for u, v in zip(it, it):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        graphs.append((n, adj))
    return graphs


def parse_lines(data):
    # Edge lines have the exact form "u v" with u, v < 40, so a table
    # from line bytes to (u, bit(v), v, bit(u)) parses a batch faster
    # than converting every number.
    toks = [str(i).encode() for i in range(40)]
    table = {toks[i] + b" " + toks[j]: (i, BIT[j], j, BIT[i])
             for i in range(40) for j in range(40)}
    get = table.__getitem__
    lines = data.splitlines()
    idx = 1
    graphs = []
    for _ in range(int(lines[0])):
        n, m = map(int, lines[idx].split())
        idx += 1
        adj = [0] * n
        for line in lines[idx:idx + m]:
            u, bv, v, bu = get(line)
            adj[u] |= bv
            adj[v] |= bu
        idx += m
        graphs.append((n, adj))
    return graphs


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = os.listdir(in_dir)
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    if len(data) > 8000:
        try:
            graphs = parse_lines(data)
        except (KeyError, ValueError, IndexError):
            graphs = parse_split(data)
    else:
        graphs = parse_split(data)
    out = "\n".join(str(solve_graph(n, adj)) for n, adj in graphs) + "\n"
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write(out)


if __name__ == "__main__":
    main()
