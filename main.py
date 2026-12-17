"""Exact minimum vertex cover solver (Python standard library only).

Reads a batch of undirected graphs from the only file in /input and writes
the exact minimum vertex cover size of each graph, one per line, to the
matching file in /output.  With no /input directory it falls back to
stdin/stdout so the public sample can be checked by hand.

Method, per graph (adjacency as 40-bit masks):
  * split into connected components and solve each apart;
  * a bipartite component is answered by Koenig's theorem (size of a
    maximum matching, Kuhn's algorithm);
  * any other component is kernelised first: isolated vertices and leaves
    join a maximum independent set, a degree-2 vertex whose neighbours are
    adjacent does too, and a degree-2 vertex with non-adjacent neighbours
    is folded into one vertex (each step is exact for the independent-set
    size, and cover = vertices - independent set);
  * the remaining core is solved as a maximum clique in the complement
    graph with a Tomita-style branch and bound: a greedy clique as the
    incumbent, a sequential colouring of the root candidates in degree
    order, and greedy colouring bounds inside the search.
"""

import os

BIT = [1 << i for i in range(40)]


def alpha_clique(adj, mask):
    """Size of a maximum independent set of the graph (adj, mask),
    computed as a maximum clique in the complement graph."""
    verts = []
    mm = mask
    while mm:
        lsb = mm & -mm
        v = lsb.bit_length() - 1
        mm ^= lsb
        verts.append(((adj[v] & mask).bit_count(), v))
    verts.sort()
    cadj = [0] * 40
    for _, v in verts:
        cadj[v] = mask & ~adj[v] & ~BIT[v]
    # Greedy clique in the complement, lowest original degree first.
    cand = mask
    best = 0
    for _, v in verts:
        if cand & BIT[v]:
            best += 1
            cand &= cadj[v]
            if not cand:
                break
    best = [best]

    def color_sort(p):
        # Greedy proper colouring of the complement induced by p;
        # returns vertices ordered by colour with their colour numbers.
        order = []
        colors = []
        color = 0
        uncolored = p
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        return order, colors

    def expand(rsize, order, colors):
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= best[0]:
                return
            cv = cadj[order[i]]
            newp = 0
            for u in order[:i]:
                if cv & BIT[u]:
                    newp |= BIT[u]
            if newp:
                o, c = color_sort(newp)
                expand(rsize + 1, o, c)
            elif rsize + 1 > best[0]:
                best[0] = rsize + 1

    # Root colouring: sequential smallest-colour assignment in degree
    # order, which bounds tighter than the plain greedy colouring here.
    classes = []
    col = {}
    for _, v in verts:
        cv = cadj[v]
        for i, cm in enumerate(classes):
            if not cv & cm:
                classes[i] = cm | BIT[v]
                col[v] = i + 1
                break
        else:
            classes.append(BIT[v])
            col[v] = len(classes)
    if len(classes) > best[0]:
        order = sorted((v for _, v in verts), key=col.__getitem__)
        expand(0, order, [col[v] for v in order])
    return best[0]


def kernel(adj_in, mask):
    """Exact degree<=2 reductions for the independent-set size.

    Returns (offset, adj, reduced_mask) with
    alpha(original) == offset + alpha(reduced).
    """
    adj = list(adj_in)
    add = 0
    m = mask
    # Worklist: only vertices whose neighbourhood changed are rechecked.
    stack = []
    mm = m
    while mm:
        lsb = mm & -mm
        stack.append(lsb.bit_length() - 1)
        mm ^= lsb

    def push_neighbours(nb_mask):
        while nb_mask:
            lsb = nb_mask & -nb_mask
            stack.append(lsb.bit_length() - 1)
            nb_mask ^= lsb

    while stack:
        v = stack.pop()
        lsb = BIT[v]
        if not m & lsb:
            continue
        nb = adj[v] & m
        d = nb.bit_count()
        if d == 0:
            add += 1
            m ^= lsb
        elif d == 1:
            # A leaf is in some maximum independent set.
            w = nb.bit_length() - 1
            add += 1
            m &= ~(lsb | nb)
            push_neighbours(adj[w] & m)
        elif d == 2:
            a_lsb = nb & -nb
            a = a_lsb.bit_length() - 1
            b = (nb ^ a_lsb).bit_length() - 1
            if adj[a] & BIT[b]:
                # Triangle corner: v replaces a or b in any optimum.
                add += 1
                m &= ~(lsb | nb)
                push_neighbours((adj[a] | adj[b]) & m)
            else:
                # Fold a, v, b into the single vertex v.
                new_nb = (adj[a] | adj[b]) & m & ~(lsb | nb)
                adj[v] = new_nb
                nn = new_nb
                while nn:
                    u_lsb = nn & -nn
                    u = u_lsb.bit_length() - 1
                    nn ^= u_lsb
                    adj[u] = (adj[u] & ~nb) | lsb
                m &= ~nb
                add += 1
                push_neighbours(new_nb)
                stack.append(v)
    return add, adj, m


def matching(adj, side_a, side_b):
    """Maximum bipartite matching size (Kuhn), smaller side on the left."""
    if side_a.bit_count() > side_b.bit_count():
        side_a, side_b = side_b, side_a
    match = {}  # right vertex -> left vertex

    def try_k(u, seen):
        nb = adj[u] & side_b
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if w in seen:
                continue
            seen.add(w)
            if w not in match or try_k(match[w], seen):
                match[w] = u
                return True
        return False

    left = []
    mm = side_a
    while mm:
        lsb = mm & -mm
        v = lsb.bit_length() - 1
        mm ^= lsb
        left.append(((adj[v] & side_b).bit_count(), v))
    left.sort()
    # Greedy maximal matching first; Kuhn then only has to augment the
    # left vertices it left unmatched, which keeps dense bipartite
    # components (complete bipartite, crowns) near-linear in practice.
    res = 0
    unmatched = []
    for _, u in left:
        nb = adj[u] & side_b
        placed = False
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if w not in match:
                match[w] = u
                res += 1
                placed = True
                break
        if not placed:
            unmatched.append(u)
    for u in unmatched:
        if try_k(u, set()):
            res += 1
    return res


def cover_size(adj):
    mask = 0
    for v, nb in enumerate(adj):
        if nb:
            mask |= BIT[v]
    if not mask:
        return 0
    total = 0
    rem = mask
    while rem:
        # One connected component, 2-coloured on the way out.
        seed = rem & -rem
        comp = seed
        frontier = seed
        rem ^= seed
        side_a = seed
        side_b = 0
        bip = True
        cur_is_a = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                lsb = f & -f
                nb |= adj[lsb.bit_length() - 1]
                f ^= lsb
            nb &= mask
            if cur_is_a:
                if nb & side_a:
                    bip = False
                nxt = nb & ~side_a & ~side_b
                side_b |= nxt
            else:
                if nb & side_b:
                    bip = False
                nxt = nb & ~side_a & ~side_b
                side_a |= nxt
            comp |= nxt
            rem &= ~nxt
            frontier = nxt
            cur_is_a = not cur_is_a
        if bip:
            total += matching(adj, side_a, side_b)
        else:
            add, adj2, red = kernel(adj, comp)
            alpha = add + (alpha_clique(adj2, red) if red else 0)
            total += comp.bit_count() - alpha
    return total


def solve(data):
    nums = list(map(int, data.split()))
    i = 1
    out = []
    for _ in range(nums[0]):
        n, m = nums[i], nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(cover_size(adj)))
    return "\n".join(out) + "\n"


def main():
    # The sandbox mounts the case at /input and /output; the kit's local
    # process driver passes the same directories through the environment.
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(in_dir + "/" + name, "rb") as fh:
            result = solve(fh.read())
        out_name = name[:-2] + "out" if name.endswith(".in") else name + ".out"
        try:
            fh = open(out_dir + "/" + out_name, "w")
        except OSError:
            os.makedirs(out_dir, exist_ok=True)
            fh = open(out_dir + "/" + out_name, "w")
        with fh:
            fh.write(result)
    else:
        chunks = []
        while True:
            chunk = os.read(0, 65536)
            if not chunk:
                break
            chunks.append(chunk)
        os.write(1, solve(b"".join(chunks)).encode())


if __name__ == "__main__":
    main()
