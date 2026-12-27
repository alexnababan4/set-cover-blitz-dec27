import os
import sys
sys.setrecursionlimit(10000)

def solve_one(U, subsets):
    full = (1 << U) - 1
    subs = list({s for s in subsets if s})
    union = 0
    for s in subs: union |= s
    if union != full: return -1
    if not full: return 0
    # dominated removal
    subs.sort(key=lambda s: -s.bit_count())
    kept=[]
    for s in subs:
        for k in kept:
            if s|k==k: break
        else: kept.append(s)
    subs=kept; n=len(subs)
    sizes=[s.bit_count() for s in subs]
    maxsize=max(sizes)
    # greedy UB (plain + few perturbed only if needed later)
    def greedy(weights=None):
        uncovered=full; picks=[]
        while uncovered:
            bi=-1; bv=-1
            if weights is None:
                for i,s in enumerate(subs):
                    v=(s&uncovered).bit_count()
                    if v>bv: bv=v; bi=i
            else:
                for i,s in enumerate(subs):
                    v=(s&uncovered).bit_count()*weights[i]
                    if v>bv: bv=v; bi=i
            picks.append(bi); uncovered&=~subs[bi]
        # redundancy
        for i in picks[::-1]:
            rest=0
            for j in picks:
                if j!=i: rest|=subs[j]
            if rest==full: picks.remove(i)
        return len(picks)
    ub=greedy()
    coverers=[[] for _ in range(U)]
    for i,s in enumerate(subs):
        m=s
        while m:
            b=m&-m; coverers[b.bit_length()-1].append(i); m^=b
    co=[0]*U
    for s in subs:
        m=s
        while m:
            b=m&-m; co[b.bit_length()-1]|=s; m^=b
    def packing(uncovered):
        rest=uncovered; pack=0
        while rest:
            b=rest&-rest; pack+=1; rest&=~co[b.bit_length()-1]
        return pack
    lb=max(packing(full), -(-U//maxsize))
    if lb>=ub: return ub
    # a few perturbed greedy to try close gap
    seed=123456789
    for _ in range(8):
        weights=[]
        for _ in range(n):
            seed=(1103515245*seed+12345)&0x7FFFFFFF
            weights.append(0.85+(seed%1000)/3000.0)
        c=greedy(weights)
        if c<ub:
            ub=c
            if lb>=ub: return ub
    prefix=[0]
    for sz in sorted(sizes,reverse=True): prefix.append(prefix[-1]+sz)
    while len(prefix)<=ub: prefix.append(prefix[-1]+maxsize)
    elem_by_coverers=sorted(range(U), key=lambda e: len(coverers[e]))
    # IDA*: try k=lb..ub-1
    def dfs(uncovered, rem, seen, subs=subs, coverers=coverers, co=co, prefix=prefix, elem_by_coverers=elem_by_coverers):
        if not uncovered: return True
        if rem==1:
            b=uncovered&-uncovered
            for i in coverers[b.bit_length()-1]:
                if subs[i]&uncovered==uncovered: return True
            return False
        prev=seen.get(uncovered)
        if prev is not None and prev>=rem: return False
        seen[uncovered]=rem
        rest=uncovered; pack=0
        while rest:
            b=rest&-rest; pack+=1
            if pack>rem: return False
            rest&=~co[b.bit_length()-1]
        if prefix[rem]<uncovered.bit_count(): return False
        branch=None
        for e in elem_by_coverers:
            if (uncovered>>e)&1:
                branch=coverers[e]; break
        tried=[]
        for i in branch:
            cov=subs[i]&uncovered
            dom=False
            for t in tried:
                if cov|t==t: dom=True; break
            if dom: continue
            tried.append(cov)
            if dfs(uncovered&~subs[i], rem-1, seen): return True
        return False
    for k in range(lb, ub):
        if dfs(full, k, {}):
            return k
    return ub


def solve_bytes(raw):
    data = list(map(int, raw.split()))
    if not data:
        return ""
    pos = 1
    out = []
    for _ in range(data[0]):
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
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                answer = solve_bytes(fh.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(answer)
    else:
        sys.stdout.write(solve_bytes(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
