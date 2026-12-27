import sys
sys.setrecursionlimit(10000)


def solve_one(U, subsets):
    full = (1 << U) - 1
    subs = list({s for s in subsets if s})
    union = 0
    for s in subs:
        union |= s
    if union != full:
        return -1
    if not full:
        return 0
    # Drop dominated subsets: a subset of another is never needed.
    subs.sort(key=lambda s: -s.bit_count())
    kept = []
    for s in subs:
        for k in kept:
            if s | k == k:
                break
        else:
            kept.append(s)
    subs = kept
    n = len(subs)

    # Upper bound: deterministic greedy variants, then drop redundant picks.
    def greedy(order_key):
        uncovered = full
        picks = []
        while uncovered:
            i = max(range(n), key=lambda j: order_key(j, uncovered))
            if not (subs[i] & uncovered):
                break
            picks.append(i)
            uncovered &= ~subs[i]
        # redundancy elimination, last picks first
        for i in list(reversed(picks)):
            rest = 0
            for j in picks:
                if j != i:
                    rest |= subs[j]
            if rest == full:
                picks.remove(i)
        return len(picks)

    ub = greedy(lambda j, u: (subs[j] & u).bit_count())
    # A few perturbed greedy passes (fixed LCG weights, deterministic).
    seed = 123456789
    for _ in range(24):
        weights = []
        for _ in range(n):
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            weights.append(0.85 + (seed % 1000) / 1000.0 * 0.3)
        cand = greedy(lambda j, u, w=weights: (subs[j] & u).bit_count() * w[j])
        if cand < ub:
            ub = cand
    best = [ub]

    coverers = [[] for _ in range(U)]
    for i, s in enumerate(subs):
        m = s
        while m:
            b = m & -m
            coverers[b.bit_length() - 1].append(i)
            m ^= b
    # co[e]: elements that some single subset covers together with e.
    co = [0] * U
    for s in subs:
        m = s
        while m:
            b = m & -m
            co[b.bit_length() - 1] |= s
            m ^= b

    seen = {}

    def dfs(uncovered, chosen):
        if not uncovered:
            if chosen < best[0]:
                best[0] = chosen
            return
        if chosen + 1 >= best[0]:
            return
        prev = seen.get(uncovered)
        if prev is not None and prev <= chosen:
            return
        seen[uncovered] = chosen
        # Packing lower bound: greedily pick uncovered elements no two of
        # which one subset can cover together; each needs its own subset.
        rest = uncovered
        pack = 0
        while rest:
            b = rest & -rest
            pack += 1
            rest &= ~co[b.bit_length() - 1]
        if chosen + pack >= best[0]:
            return
        # Coverage lower bound.
        maxcov = 1
        for s in subs:
            c = (s & uncovered).bit_count()
            if c > maxcov:
                maxcov = c
        if chosen + -(-uncovered.bit_count() // maxcov) >= best[0]:
            return
        # Branch on the uncovered element with the fewest coverers.
        m = uncovered
        branch = None
        while m:
            b = m & -m
            lst = coverers[b.bit_length() - 1]
            if branch is None or len(lst) < len(branch):
                branch = lst
                if len(lst) <= 2:
                    break
            m ^= b
        cands = sorted(branch, key=lambda i: -(subs[i] & uncovered).bit_count())
        # Skip a candidate whose new coverage is inside another candidate's.
        covers = [subs[i] & uncovered for i in cands]
        for a, i in enumerate(cands):
            ca = covers[a]
            dominated = False
            for b in range(a):
                if ca | covers[b] == covers[b]:
                    dominated = True
                    break
            if not dominated:
                dfs(uncovered & ~subs[i], chosen + 1)

    dfs(full, 0)
    return best[0]


def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    pos = 0
    t = data[pos]
    pos += 1
    out = []
    for _ in range(t):
        if pos + 1 >= len(data):
            break
        U, M = data[pos], data[pos + 1]
        pos += 2
        subsets = []
        for _ in range(M):
            k = data[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << data[pos]
                pos += 1
            subsets.append(mask)
        out.append(str(solve_one(U, subsets)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
