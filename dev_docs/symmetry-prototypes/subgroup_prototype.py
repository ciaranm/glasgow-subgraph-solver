"""Checks counting when the group used is smaller than the pattern's automorphism group.
See ../symmetry-handling.md. Pattern symmetries, injective, compared with brute force.

global:    one random subgroup, fixed at the start, with exact stabilisers inside it. The count is
           its order times the solutions found.
nested:    each node uses a random subgroup of its parent's group that fixes the branching vertex.
           The count is the sum, over the solutions found, of the product of the orbit sizes used.
unnested:  each node uses a random subgroup of the true stabiliser, chosen afresh.
partial:   each node uses the true stabiliser, but takes the orbit over only some of its elements.

Every line in capitals should be zero. The other "wrong" lines are expected not to be: they show
what is unsafe."""
import random, time
from multiprocessing import Pool
from collections import Counter
from instances import arguments, graph, maps

def closure(gens,n):
    i=tuple(range(n)); S={i}; todo=[i]
    while todo:
        a=todo.pop()
        for g in gens:
            b=tuple(g[a[j]] for j in range(n))
            if b not in S: S.add(b); todo.append(b)
    return list(S)
def thin(H,n,r):
    if len(H)<=1 or r.random()<.3: return H
    return closure(r.sample(H,r.randint(0,min(2,len(H)))),n)
def solve(P,T,ind,G,mode,variant,salt):
    """Returns the weight of each solution found. mode: prop | skip, as in search_prototype.py"""
    n,m=len(P),len(T); leaves=[]
    def assign(dom,p,t):
        d=list(dom)
        for q in range(n):
            if q==p: d[q]=frozenset([t]); continue
            d[q]=frozenset(u for u in d[q] if u!=t and ((T[t][u]==P[p][q]) if ind else T[t][u]>=P[p][q]))
            if not d[q]: return None
        return d
    def go(A,dom,ban,H,w):
        if len(A)==n: leaves.append(w); return
        r=random.Random(hash((salt,tuple(sorted(A.items())))))
        free=[q for q in range(n) if q not in A]; r.shuffle(free)
        p=min(free,key=lambda q:len(dom[q])); vals=sorted(dom[p]); r.shuffle(vals)
        if variant=='partial': OG=frozenset(g[p] for g in r.sample(H,r.randint(1,len(H))))|{p}
        else: OG=frozenset(g[p] for g in H)
        if variant=='unnested': H2=thin([g for g in G if all(g[a]==a for a in A) and g[p]==p],n,r)
        elif variant=='nested': H2=thin([g for g in H if g[p]==p],n,r)
        else: H2=[g for g in H if g[p]==p]
        dom=list(dom)
        for t in vals:
            if t not in dom[p] or (p,t) in ban: continue
            d2=assign(dom,p,t)
            if d2 is not None: go({**A,p:t},d2,ban,H2,w*len(OG))
            if mode=='prop':
                for q in OG: dom[q]=dom[q]-{t}
                if any(not dom[q] for q in free): break
            else: ban=ban|{(q,t) for q in OG}
    go({},[frozenset(range(m))]*n,frozenset(),G,1)
    return leaves
def work(a):
    seed,end=a; r=random.Random(seed); C=Counter()
    while time.time()<end:
        P=graph(r.randint(3,6),r); T=graph(r.randint(5,7),r); ind=r.random()<.5
        G=maps(P,P,True)
        if len(G)<2 or len(G)>800: continue
        total=len(maps(P,T,ind)); C['instances']+=1; salt=r.random(); n=len(P)
        S=closure(r.sample(G,r.randint(0,2)),n); C['global: instances with a proper subgroup']+=len(S)<len(G)
        for mode in('prop','skip'):
            lv=solve(P,T,ind,S,mode,'exact',salt)
            C[f'global/{mode}: WRONG COUNT']+=len(lv)*len(S)!=total
            C[f'global/{mode}: wrong with the order of the full group']+=len(lv)*len(G)!=total
            C[f'nested/{mode}: WRONG COUNT']+=sum(solve(P,T,ind,G,mode,'nested',salt))!=total
            for v in('unnested','partial'):
                C[f'{v}/{mode}: wrong count']+=sum(solve(P,T,ind,G,mode,v,salt))!=total
    return C
if __name__ == '__main__':
    args = arguments(__doc__, 40)
    end = time.time() + args.seconds; t = Counter()
    with Pool(args.workers) as pool:
        for c in pool.map(work, [(args.seed + i, end) for i in range(args.workers)]): t.update(c)
    for k in sorted(t): print(f'{k:60} {t[k]}')
    raise SystemExit(any(v for k, v in t.items() if 'WRONG' in k))
