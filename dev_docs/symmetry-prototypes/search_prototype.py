"""Checks refutation-order symmetry breaking against brute force. See ../symmetry-handling.md.

P, T and PT are pattern, target, and both kinds of symmetry. "prop" deletes values from
domains, "skip" only skips them when branching. Every line in capitals should be zero."""
import random, time
from fractions import Fraction
from multiprocessing import Pool
from collections import Counter
from instances import arguments, graph, maps, orbits

class Restart(Exception): pass
def solve(P,T,ind,G,K,mode,salt,first=False,nogoods=None,limit=None):
    """mode: none | prop (delete from domains) | skip (only skip at branching)"""
    n,m=len(P),len(T); st={'nodes':0,'fails':0}; leaves=[]; new=[]
    def assign(dom,p,t):
        d=list(dom)
        for q in range(n):
            if q==p: d[q]=frozenset([t]); continue
            d[q]=frozenset(u for u in d[q] if u!=t and ((T[t][u]==P[p][q]) if ind else T[t][u]>=P[p][q]))
            if not d[q]: return None
        return d
    def go(A,dom,ban,H,L,tr):
        st['nodes']+=1
        if len(A)==n: leaves.append((tuple(A[i] for i in range(n)),tr)); return first
        r=random.Random(hash((salt,tuple(sorted(A.items())))))
        free=[q for q in range(n) if q not in A]; r.shuffle(free)
        p=min(free,key=lambda q:len(dom[q])); vals=sorted(dom[p]); r.shuffle(vals)
        OG=frozenset(g[p] for g in H); H2=[g for g in H if g[p]==p]; dom=list(dom); done=[]
        try:
            for t in vals:
                if t not in dom[p] or (p,t) in ban: continue
                OK=frozenset(k[t] for k in L); L2=[k for k in L if k[t]==t]
                A2={**A,p:t}; s=frozenset(A2.items())
                d2=None if nogoods and any(x<=s for x in nogoods) else assign(dom,p,t)
                if d2 is not None:
                    if go(A2,d2,ban,H2,L2,tr+((OG,OK),)): return True
                else: st['fails']+=1
                done.append(s)
                if mode=='prop':
                    for q in OG: dom[q]=dom[q]-OK
                    if any(not dom[q] for q in free): break
                elif mode=='skip': ban=ban|{(q,u) for q in OG for u in OK}
                if limit is not None and st['fails']>=limit: raise Restart
        except Restart: new.extend(done); raise
        return False
    full=[frozenset(range(m))]*n
    try: go({},full,frozenset(),G,K,()); st['restart']=False
    except Restart: st['restart']=True
    return st,leaves,new
def weight(f,tr):
    w=Fraction(1)
    for OG,OK in tr: w*=Fraction(len(OG)*len(OK),sum(f[q] in OK for q in OG))
    return w
def work(a):
    seed,end=a; r=random.Random(seed); C=Counter()
    while time.time()<end:
        P=graph(r.randint(3,5),r); T=graph(r.randint(5,7),r); ind=r.random()<.5
        sols=maps(P,T,ind); G,K=maps(P,P,True),maps(T,T,True)
        if len(G)*len(K)>3000: continue
        C['instances']+=1; I,J=[tuple(range(len(P)))],[tuple(range(len(T)))]; salt=r.random()
        b,_,_=solve(P,T,ind,I,J,'none',salt); b1,_,_=solve(P,T,ind,I,J,'none',salt,True)
        for nm,g,k in(('P',G,J),('T',I,K),('PT',G,K)):
            ix,nc=orbits(sols,g,k)
            for mode in('prop','skip'):
                s,lv,_=solve(P,T,ind,g,k,mode,salt); key=f'{nm}/{mode}: '
                C[key+'base nodes']+=b['nodes']; C[key+'nodes']+=s['nodes']
                C[key+'LOST CLASS']+=len({ix[f] for f,_ in lv})!=nc
                C[key+'duplicates left']+=len(lv)>nc
                C[key+'WRONG COUNT']+=sum(weight(f,tr) for f,tr in lv)!=len(sols)
                if nm=='P': C[key+'|G|*reps WRONG']+=len(lv)*len(G)!=len(sols)
                C[key+'all: worse than baseline']+=s['nodes']>b['nodes']
                s1,l1,_=solve(P,T,ind,g,k,mode,salt,True)
                C[key+'WRONG DECISION']+=bool(l1)!=bool(sols)
                C[key+'first: worse than baseline']+=s1['nodes']>b1['nodes']
            # decision with restarts, fresh heuristics each time, nogoods plus every symmetric image
            ng=set(); i=0
            while True:
                i+=1; s,lv,new=solve(P,T,ind,g,k,'prop',(salt,i),True,ng,i)
                for x in new: ng|={frozenset((a[p],c[t]) for p,t in x) for a in g for c in k}
                if lv or not s['restart']: break
            C[f'{nm}/restarts: runs']+=1; C[f'{nm}/restarts: restarts']+=i-1
            C[f'{nm}/restarts: WRONG DECISION']+=bool(lv)!=bool(sols)
            C[f'{nm}/restarts: INVALID NOGOOD']+=any(x<=frozenset(enumerate(f)) for x in ng for f in sols)
    return C
if __name__ == '__main__':
    args = arguments(__doc__, 40)
    end = time.time() + args.seconds; t = Counter()
    with Pool(args.workers) as pool:
        for c in pool.map(work, [(args.seed + i, end) for i in range(args.workers)]):
            for k, v in c.items(): t[k] += v
    for k in t: print(f'{k:40} {t[k]}')
    raise SystemExit(any(v for k, v in t.items() if any(x in k for x in ('WRONG', 'LOST', 'INVALID'))))
