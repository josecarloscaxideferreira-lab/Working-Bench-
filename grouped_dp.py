import time
from stageC_lib import check_cover
def min_cover_group_w(v, ev, allowed, forced, exact):
    """Exact minimum cover using one DP layer per prime (as proposed). Returns (minimum, witness_indices)."""
    idx = {e: i for i, e in enumerate(ev)}
    bm = lambda mask: sum(1 << idx[e] for e in mask)
    forced_mask = sum(1 << idx[e] for e in forced) if exact else 0
    full = (1 << len(ev)) - 1
    groups = {}
    for j in sorted(allowed):
        p, mask, kind = v[j]
        groups.setdefault(p, []).append((j, bm(mask)))
    dp = {0: (0, ())}
    stats=[1]
    for p in sorted(groups):
        old = dp; new = dp.copy()
        for state, (cost, witness) in old.items():
            for j, mask in groups[p]:
                if exact and (state & mask & forced_mask): continue
                nxt = state | mask; cand = cost + 1; prev = new.get(nxt)
                if prev is None or cand < prev[0]: new[nxt] = (cand, witness + (j,))
        dp = new; stats.append(len(dp))
    ans = dp.get(full)
    min_cover_group_w.max_states=max(stats)
    if ans is None: return None, None
    best, witness = ans
    assert check_cover(v, ev, list(witness), size=best, allowed=allowed, forced=forced if exact else None)
    return best, list(witness)

def prune_dominated(v, allowed, forced, exact):
    """Within each prime group drop M1 if some M2 of the same prime has M1 <= M2 (ties: keep lowest index).
    exact-once variant: additionally require M2 & forced == M1 & forced (M2 adds no forced event)."""
    keep=set(allowed); by={}
    for j in sorted(allowed): by.setdefault(v[j][0],[]).append(j)
    for p,js in by.items():
        for a in js:
            Ma=set(v[a][1])
            for b in js:
                if a==b: continue
                Mb=set(v[b][1])
                if Ma<=Mb and (Ma!=Mb or b<a) and (not exact or (Mb&forced)==(Ma&forced)):
                    keep.discard(a); break
    return keep
