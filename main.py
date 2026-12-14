"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Minimum vertex cover size = N - (maximum independent set size), and a
maximum independent set of G is a maximum clique of the complement of G.
The core solver is therefore a Tomita-style maximum-clique branch and
bound on the complement graph, using Python integers as bitmasks and a
greedy coloring of the candidate set as the upper bound.  Sparse graphs
first go through leaf/isolated reductions and a connected-component
split; bipartite components are finished exactly with a maximum
matching (Koenig's theorem) and clique components trivially.  Graphs
with a wide degree spread are relabelled by ascending degree first,
which makes the greedy coloring much tighter on sparse instances.

Reads the single batch file /input/<id>.in and writes one integer per
graph to /output/<id>.out.
"""

import os

BITS = [1 << i for i in range(64)]


def alpha_tomita(adj, n, mask):
    """Size of a maximum independent set inside the vertex set `mask`."""
    full = (1 << n) - 1
    cadj = [full & ~adj[v] & ~BITS[v] for v in range(n)]

    # Cheap lower bound: greedy independent set in index order.
    blocked = 0
    best = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        if not blocked & lsb:
            best += 1
            blocked |= adj[v] | lsb

    # Color the root candidate set once; the number of colors is an
    # upper bound on alpha, and the coloring is reused by expand().
    verts = []
    colors = []
    color = 0
    p = mask
    while p:
        color += 1
        q = p
        while q:
            lsb = q & -q
            v = lsb.bit_length() - 1
            verts.append(v)
            colors.append(color)
            p ^= lsb
            q &= ~lsb & ~cadj[v]
    if color <= best:
        return best

    best_box = [best]

    def expand(cand, depth, verts, colors):
        b = best_box[0]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= b:
                return
            v = verts[i]
            new_cand = cand & cadj[v]
            if new_cand:
                if depth + 1 + new_cand.bit_count() > b:
                    # Greedy-color the child candidate set.
                    cverts = []
                    ccolors = []
                    c = 0
                    p = new_cand
                    while p:
                        c += 1
                        q = p
                        while q:
                            lsb = q & -q
                            w = lsb.bit_length() - 1
                            cverts.append(w)
                            ccolors.append(c)
                            p ^= lsb
                            q &= ~lsb & ~cadj[w]
                    if depth + 1 + c > b:
                        expand(new_cand, depth + 1, cverts, ccolors)
                        b = best_box[0]
            elif depth + 1 > b:
                b = depth + 1
                best_box[0] = b
            cand &= ~BITS[v]

    expand(mask, 0, verts, colors)
    return best_box[0]


def bipartite_matching(adj, comp):
    """Maximum matching size if the component `comp` is bipartite, else -1."""
    seed = (comp & -comp).bit_length() - 1
    black = BITS[seed]
    white = 0
    seen = black
    frontier = black
    while frontier:
        nxt = 0
        m = frontier
        while m:
            lsb = m & -m
            nxt |= adj[lsb.bit_length() - 1]
            m ^= lsb
        nxt &= comp
        if frontier & black:
            if nxt & black:
                return -1
            frontier = nxt & ~seen
            white |= frontier
        else:
            if nxt & white:
                return -1
            frontier = nxt & ~seen
            black |= frontier
        seen |= frontier

    match_r = [-1] * 64

    def augment(u, seen_mask):
        m = adj[u] & comp
        while m:
            lsb = m & -m
            w = lsb.bit_length() - 1
            m ^= lsb
            if seen_mask[0] & lsb:
                continue
            seen_mask[0] |= lsb
            if match_r[w] < 0 or augment(match_r[w], seen_mask):
                match_r[w] = u
                return True
        return False

    cnt = 0
    m = black
    while m:
        lsb = m & -m
        if augment(lsb.bit_length() - 1, [0]):
            cnt += 1
        m ^= lsb
    return cnt


def solve_sparse(adj, n):
    """Reductions + component split; exact for any graph, fast when sparse."""
    mask = (1 << n) - 1
    total = 0
    # Isolated vertices never belong to a cover; for a leaf, some minimum
    # cover contains its only neighbor, so take the neighbor and drop both.
    while True:
        m = mask
        changed = False
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if not mask & lsb:
                continue
            nb = adj[v] & mask
            d = nb.bit_count()
            if d == 0:
                mask ^= lsb
                changed = True
            elif d == 1:
                total += 1
                mask &= ~nb & ~lsb
                changed = True
        if not changed:
            break

    while mask:
        # Flood-fill one connected component with bitmask frontier expansion.
        seed = (mask & -mask).bit_length() - 1
        comp = BITS[seed]
        frontier = comp
        while frontier:
            nxt = 0
            m = frontier
            while m:
                lsb = m & -m
                nxt |= adj[lsb.bit_length() - 1]
                m ^= lsb
            frontier = nxt & mask & ~comp
            comp |= frontier
        mask &= ~comp
        k = comp.bit_count()
        if k == 1:
            continue
        sdeg = 0
        m = comp
        while m:
            lsb = m & -m
            sdeg += (adj[lsb.bit_length() - 1] & comp).bit_count()
            m ^= lsb
        if sdeg == k * (k - 1):
            total += k - 1  # a clique needs all but one vertex
            continue
        matching = bipartite_matching(adj, comp)
        if matching >= 0:
            total += matching  # Koenig: min cover = max matching
        else:
            total += k - alpha_tomita(adj, n, comp)
    return total


def solve_graph(adj, n):
    """Exact minimum vertex cover size of one graph given by bitmask rows."""
    if n == 0:
        return 0
    degs = [adj[v].bit_count() for v in range(n)]
    deg_sum = sum(degs)
    if deg_sum == 0:
        return 0
    avg = deg_sum / n
    mn = min(degs)
    mx = max(degs)
    if n > 20 and avg <= 8 and (mn <= 2 or avg < 3.5):
        return solve_sparse(adj, n)
    if n > 20 and avg <= 9 and mx - mn >= 4:
        # Relabel by ascending degree: low-degree vertices first makes the
        # greedy coloring of the complement far tighter on such graphs.
        order = sorted(range(n), key=lambda v: degs[v])
        pos = [0] * n
        for i, v in enumerate(order):
            pos[v] = i
        nadj = [0] * n
        for i, v in enumerate(order):
            m = adj[v]
            nm = 0
            while m:
                lsb = m & -m
                nm |= BITS[pos[lsb.bit_length() - 1]]
                m ^= lsb
            nadj[i] = nm
        return n - alpha_tomita(nadj, n, (1 << n) - 1)
    return n - alpha_tomita(adj, n, (1 << n) - 1)


# Digit bytes map to their values, whitespace to the separator 255.
_DIGITS = bytes.maketrans(b"0123456789 \t\r\n",
                          bytes([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 255, 255, 255, 255]))


def parse_ints(raw):
    """All non-negative integers in `raw`, in order (input is digits and
    whitespace only, per the problem format)."""
    out = []
    cur = -1
    for c in raw.translate(_DIGITS):
        if c == 255:
            if cur >= 0:
                out.append(cur)
                cur = -1
        elif cur < 0:
            cur = c
        else:
            cur = cur * 10 + c
    if cur >= 0:
        out.append(cur)
    return out


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = parse_ints(fh.read())
    out = []
    idx = 1
    for _ in range(data[0]):
        n = data[idx]
        m = data[idx + 1]
        idx += 2
        adj = [0] * n
        seg = data[idx:idx + 2 * m]
        idx += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        out.append(str(solve_graph(adj, n)))
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
