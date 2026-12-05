from itertools import product
from collections import Counter, defaultdict
from sympy import factorint

D = (1, 3, 7, 9)
L = 6
R = 10**L - 1
EXCEPTIONAL = tuple(p for p in factorint(R))
assert EXCEPTIONAL == (3, 7, 11, 13, 37)

def word_data(d):
    A = [0]; power = 1; B = 0
    for digit in d:
        B += digit * power
        A.append(B)
        power *= 10
    return B, A

def event_list(d):
    return [(i, e) for i in range(L) for e in D if e != d[i]]

def ordinary_masks(d, B, A):
    events = event_list(d)
    candidates = set(); N = {}
    for i, e in events:
        n = B + R * (A[i] + e * 10**i)
        N[i, e] = n
        for p in factorint(n):
            if p > 5 and R % p != 0:
                candidates.add(int(p))
    selected_values = [B + R * A[i + 1] for i in range(L)]
    masks = {}
    for p in sorted(candidates):
        if any(s % p == 0 for s in selected_values):
            continue
        mask = frozenset(ev for ev, n in N.items() if n % p == 0)
        if mask:
            masks[p] = mask
    return masks

def exceptional_masks(d, B, A):
    result = {}
    for p in EXCEPTIONAL:
        if B % p != 0:
            result[p] = tuple(); continue
        forbidden = {A[j] % p for j in range(1, L + 1)}
        fibres = defaultdict(set)
        for i, e in event_list(d):
            residue = (A[i] + e * 10**i) % p
            if residue not in forbidden:
                fibres[residue].add((i, e))
        result[p] = tuple(frozenset(m) for _, m in sorted(fibres.items()) if m)
    return result

def generate_masks(d):
    B, A = word_data(d)
    return ordinary_masks(d, B, A), exceptional_masks(d, B, A)

def domination_profile(d):
    ordinary, exceptional = generate_masks(d)
    ol = tuple(ordinary.values())
    nd = []
    for p in EXCEPTIONAL:
        if any(not any(M <= N for N in ol) for M in exceptional[p]):
            nd.append(p)
    return tuple(nd)

def direct_exceptional_masks(d, p):
    B, A = word_data(d)
    if B % p != 0: return set()
    masks = set()
    for x0 in range(p):
        x = x0; bad = False; mask = set()
        for i in range(L):
            if x == d[i] % p:
                bad = True; break
            for e in D:
                if e != d[i] and x == e % p:
                    mask.add((i, e))
            x = ((x - d[i]) * pow(10, -1, p)) % p
        if not bad and mask:
            masks.add(frozenset(mask))
    return masks

def check_exceptional_generator(d):
    _, gen = generate_masks(d)
    mism = 0
    for p in EXCEPTIONAL:
        if set(gen[p]) != direct_exceptional_masks(d, p):
            mism += 1
    return mism

def main():
    counts = Counter(); mism = 0; profiles = {}
    for d in product(D, repeat=L):
        mism += check_exceptional_generator(d)
        pr = domination_profile(d)
        profiles[d] = pr
        counts[len(pr)] += 1
    print("mismatches", mism)
    for k in range(6): print(k, counts[k])
    print("total", sum(counts.values()))
    import pickle; pickle.dump(profiles, open("profiles.pkl","wb"))
if __name__ == "__main__":
    main()
