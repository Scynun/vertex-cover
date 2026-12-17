"""Exact minimum vertex cover solver (Python standard library only).

Reads a batch of undirected graphs from the only file in /input and writes
the exact minimum vertex cover size of each graph, one per line, to the
matching file in /output.  With no /input directory it falls back to
stdin/stdout so the public sample can be checked by hand.

Method, per graph (adjacency as 40-bit masks):
  * split into connected components and solve each apart;
  * a bipartite component is answered by Koenig's theorem (size of a
    maximum matching, greedy first then Kuhn augmentation);
  * any other component is kernelised first: isolated vertices and leaves
    join a maximum independent set, a degree-2 vertex whose neighbours are
    adjacent does too, and a degree-2 vertex with non-adjacent neighbours
    is folded into one vertex (each step is exact for the independent-set
    size, and cover = vertices - independent set);
  * the remaining core is solved as a maximum clique in the complement
    graph with a Tomita-style branch and bound: a sequential colouring of
    the root candidates in degree order gives the bound, a dynamic
    min-degree greedy independent set improved by (1,2)-swaps gives the
    incumbent, and greedy colouring bounds prune inside the search.
    Colourings are packed into single integers (vertex | colour << 6)
    and the candidate prefix masks are maintained incrementally while
    branching, so a search node allocates one small list.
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
    # Greedy independent set, lowest degree first.
    cand = mask
    best = 0
    best_set = 0
    for _, v in verts:
        if cand & BIT[v]:
            best += 1
            best_set |= BIT[v]
            cand &= cadj[v]
            if not cand:
                break
    # Root colouring of the complement: sequential smallest-colour
    # assignment in degree order bounds tighter than greedy colouring.
    classes = []
    col = [0] * 40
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
    bound = len(classes)
    if bound <= best:
        return best
    # The incumbent heuristics below pay off only on larger, sparser
    # cores; on small or dense cores the static greedy is already
    # close and the search is cheap either way.
    hard = len(verts) >= 22 and sum(d for d, _ in verts) <= len(verts) ** 2 // 2
    # Dynamic min-degree greedy: repeatedly take a vertex of fewest
    # neighbours among those left.  Abandon it as soon as it can no
    # longer beat the incumbent (its set may still feed the swaps).
    cand = mask
    b = 0
    iset = 0
    while cand and hard:
        if b + cand.bit_count() <= best:
            break
        mm = cand
        bv = -1
        bd = 99
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (adj[v] & cand).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d <= 1:
                    break
        b += 1
        iset |= BIT[bv]
        cand &= cadj[bv]
    if b > best:
        best = b
        best_set = iset
        if best >= bound:
            return best
    # (1,2)-swap improvement of the incumbent independent set: a vertex
    # of the set whose outside neighbours with no other set neighbour
    # contain two non-adjacent vertices can be replaced by both.
    iset = best_set
    for _ in range(20 if hard else 0):
        mm = mask & ~iset
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if not adj[v] & iset:
                iset |= lsb
        groups = {}
        mm = mask & ~iset
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            nb = adj[v] & iset
            if nb and not nb & (nb - 1):
                w = nb.bit_length() - 1
                groups[w] = groups.get(w, 0) | lsb
        done = False
        for w, grp in groups.items():
            mm = grp
            while mm and not done:
                lsb = mm & -mm
                u = lsb.bit_length() - 1
                mm ^= lsb
                rest = grp & ~adj[u] & ~lsb
                if rest:
                    v = (rest & -rest).bit_length() - 1
                    iset = (iset & ~BIT[w]) | BIT[u] | BIT[v]
                    done = True
            if done:
                break
        if not done:
            break
    if iset.bit_count() > best:
        best = iset.bit_count()
        if best >= bound:
            return best

    def color_sort(p):
        # Greedy proper colouring of the complement induced by p;
        # returns vertices packed with their colour numbers, colour
        # classes in increasing order.
        packed = []
        append = packed.append
        color = 0
        uncolored = p
        while uncolored:
            color += 1
            avail = uncolored
            cs = color << 6
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                append(v | cs)
                uncolored ^= lsb
                avail &= ~(cadj[v] | lsb)
        return packed

    def expand(rsize, packed, p):
        nonlocal best
        rem = p
        for i in range(len(packed) - 1, -1, -1):
            pc = packed[i]
            if rsize + (pc >> 6) <= best:
                return
            v = pc & 63
            newp = rem & cadj[v]
            rem ^= BIT[v]
            if newp:
                if rsize + 1 + newp.bit_count() > best:
                    expand(rsize + 1, color_sort(newp), newp)
            elif rsize + 1 > best:
                best = rsize + 1

    order = sorted((v for _, v in verts), key=col.__getitem__)
    expand(0, [v | (col[v] << 6) for v in order], mask)
    return best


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
    match = [-1] * 40  # right vertex -> left vertex

    def try_k(u, seen):
        nb = adj[u] & side_b
        while nb:
            lsb = nb & -nb
            w = lsb.bit_length() - 1
            nb ^= lsb
            if seen >> w & 1:
                continue
            seen |= lsb
            if match[w] < 0 or try_k(match[w], seen):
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
            if match[w] < 0:
                match[w] = u
                res += 1
                placed = True
                break
        if not placed:
            unmatched.append(u)
    for u in unmatched:
        if try_k(u, 0):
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
        end = i + 2 * m
        while i < end:
            u = nums[i]
            v = nums[i + 1]
            i += 2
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
