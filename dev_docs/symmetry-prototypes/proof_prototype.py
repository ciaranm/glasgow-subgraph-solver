"""Writes VeriPB proofs using the refutation order, and checks them. See ../symmetry-handling.md.

Needs veripb on the PATH. Every proof should verify, apart from the two deliberate failures:
putting nogoods in the core, and using the identity as the witness."""
import random, re, shutil, subprocess, tempfile, time
from multiprocessing import Pool
from collections import Counter
from instances import arguments, graph, maps

class Restart(Exception): pass
def opb(P,T,ind):
    n,m=len(P),len(T); L=[]
    for p in range(n):
        L.append(' '.join(f'1 x{p}_{t}' for t in range(m))+' >= 1 ;'); L.append(' '.join(f'-1 x{p}_{t}' for t in range(m))+' >= -1 ;')
    for t in range(m): L.append(' '.join(f'-1 x{p}_{t}' for p in range(n))+' >= -1 ;')
    for p in range(n):
        for q in range(n):
            if p==q or not(P[p][q] or ind): continue
            for t in range(m):
                L.append(f'1 ~x{p}_{t} '+' '.join(f'1 x{q}_{u}' for u in range(m) if u!=t and T[t][u]==P[p][q])+' >= 1 ;')
    return L
def search(P,T,ind,G,K,salt,restarts,images):
    """events: ('ref',cube) | ('sym',cube,g,k) ; cube is a tuple of (p,t)"""
    n,m=len(P),len(T); ev=[]; ng=set(); st=Counter()
    def assign(dom,p,t):
        d=list(dom)
        for q in range(n):
            if q==p: d[q]=frozenset([t]); continue
            d[q]=frozenset(u for u in d[q] if u!=t and ((T[t][u]==P[p][q]) if ind else T[t][u]>=P[p][q]))
            if not d[q]: return None
        return d
    def go(A,dom,H,L,it,lim):
        st['nodes']+=1
        if len(A)==n: return dict(A)
        r=random.Random(hash((salt,it,A))); free=[q for q in range(n) if q not in dict(A)]; r.shuffle(free)
        p=min(free,key=lambda q:len(dom[q])); vals=sorted(dom[p]); r.shuffle(vals); dom=list(dom)
        for t in vals:
            if t not in dom[p]: continue
            A2=A+((p,t),); s=frozenset(A2)
            d2=None if any(x<=s for x in ng) else assign(dom,p,t)
            if d2 is not None:
                f=go(A2,d2,[g for g in H if g[p]==p],[k for k in L if k[t]==t],it,lim)
                if f: return f
            else: st['fails']+=1
            ev.append(('ref',A2))
            if restarts: ng.add(s)
            seen={(p,t)}
            for g in H:
                for k in L:
                    q,u=g[p],k[t]
                    if (q,u) in seen: continue
                    seen.add((q,u))
                    if u in dom[q]: ev.append(('sym',A2,g,k)); dom[q]=dom[q]-{u}
            if restarts and st['fails']>=lim:
                raise Restart
            if any(not dom[q] for q in free): break
        return None
    it=0; rr=random.Random(salt)
    while True:
        it+=1; st['fails']=0
        try: f=go((),[frozenset(range(m))]*n,G,K,it,it); break
        except Restart:
            st['restarts']+=1
            if images:  # arbitrary images of arbitrary old nogoods: g need not fix anything
                refs=[e[1] for e in ev if e[0]=='ref']
                for _ in range(3):
                    c=rr.choice(refs); g,k=rr.choice(G),rr.choice(K); im=frozenset((g[p],k[t]) for p,t in c)
                    if im not in ng: ev.append(('sym',c,g,k)); ng.add(im); st['image nogoods']+=1
    return f,ev,st
def proof(P,T,ev,F):
    n,m=len(P),len(T); idx={}
    for e in ev:
        if e[0]=='sym': idx.setdefault(e[1],None)
    i=0
    for e in ev:                      # number the used cubes in order of (first) refutation
        if e[0]=='ref' and e[1] in idx and idx[e[1]] is None: i+=1; idx[e[1]]=i
    M=i; cubes=sorted(idx,key=idx.get); o=['pseudo-Boolean proof version 3.0',f'f {F} ;']
    neg=lambda c:' '.join(f'1 ~x{p}_{t}' for p,t in c)
    if M:
        R=range(1,M+1)
        for c in cubes:
            j=idx[c]
            for p,t in c: o.append(f'red 1 ~d{j} 1 x{p}_{t} >= 1 : d{j} -> 0 ;')
            o.append(f'red 1 ~s{j} 1 d{j} '+(f'1 s{j-1} ' if j>1 else '')+f'>= 1 : s{j} -> 0 ;')
        nd=sum(len(c)+1 for c in cubes); o.append(f'core range {F+1} {F+nd+1} ;')
        v=lambda a:' '.join(f'{a}{j}' for j in R)
        o+=['def_order refuted','vars',f'left {v("u")} ;',f'right {v("v")} ;','aux ;','end ;','def']+[f'1 u{j} 1 ~v{j} >= 1 ;' for j in R]+['end ;']
        o+=['transitivity','vars',f'fresh_right {v("w")} ;','end ;','proof']
        for j in R: o+=[f'proofgoal #{j}','rup >= 1 ;','qed : -1 ;']
        o+=['qed ;','end ;','end ;',f'load_order refuted {v("s")} ;']
    done=0; first=set()
    for e in ev:
        c=e[1]
        if e[0]=='ref':
            o.append('rup '+neg(c)+' >= 1 ;')
            if c in idx and c not in first:
                first.add(c); i=idx[c]; o+= [f'rup 1 ~d{i} >= 1 ;',f'rup 1 ~s{i} >= 1 ;']
        else:
            g,k=e[2],e[3]; i=idx[c]
            w=[f'x{a}_{b} -> x{g[a]}_{k[b]}' for a in range(n) for b in range(m) if (g[a],k[b])!=(a,b)]
            w+=[f'd{j} -> {int(j==i)}' for j in range(i,M+1)]+[f's{j} -> 1' for j in range(i,M+1)]
            tgt=[(g[p],k[t]) for p,t in c]
            o.append('dom '+neg(tgt)+' >= 1 : '+' '.join(w)+' ;')
    o+=['rup >= 1 ;','output NONE ;','conclusion UNSAT : -1 ;','end pseudo-Boolean proof ;']
    return o,M
def check(L, o, d, name='t'):
    f = f'{d}/{name}'; open(f+'.opb','w').write('\n'.join(L)+'\n'); open(f+'.pbp','w').write('\n'.join(o)+'\n')
    r = subprocess.run(['veripb', f+'.opb', f+'.pbp'], capture_output=True, text=True)
    return 's VERIFIED UNSAT' in r.stdout

def work(a):
    seed, end, d = a; r = random.Random(seed); C = Counter(); nm = f'w{seed}'
    while time.time() < end:
        P = graph(r.randint(3,5), r); T = graph(r.randint(4,6), r); ind = r.random() < .5
        if maps(P,T,ind): continue
        G,K = maps(P,P,True), maps(T,T,True); I,J = [tuple(range(len(P)))], [tuple(range(len(T)))]
        if len(G)*len(K) > 1500: continue
        L = opb(P,T,ind)
        for kind,g,k in (('P',G,J),('T',I,K),('PT',G,K)):
            for rs in (False,True):
                _,ev,st = search(P,T,ind,g,k,r.random(),rs,rs)
                if not any(e[0]=='sym' for e in ev): continue
                key = f'{kind}{" with restarts and images of old nogoods" if rs else ""}: '; o,_ = proof(P,T,ev,len(L))
                C[key+'proofs'] += 1; C[key+'NOT VERIFIED'] += not check(L,o,d,nm)
                if r.random() > .2: continue
                # pick a dom step, and if rup cannot do its job, check the deliberate failures
                i = r.choice([j for j,l in enumerate(o) if l.startswith('dom')]); h,w = o[i][4:-2].split(' : ')
                if check(L, o[:i]+[f'rup {h} ;']+o[i+1:], d, nm): continue
                C['needs dominance'] += 1
                C['needs dominance: IDENTITY WITNESS ACCEPTED'] += check(L, o[:i]+[f"dom {h} : {' '.join(re.findall(r'[ds][0-9]+ -> [01]',w))} ;"]+o[i+1:], d, nm)
                q = []; loaded = False
                for l in o:
                    q.append(l); loaded = loaded or l.startswith('load_order')
                    if loaded and l.startswith('rup 1 ~x'): q.append('core id -1 ;')
                C['needs dominance: verified with nogoods in the core'] += check(L,q,d,nm)
    return C

if __name__ == '__main__':
    args = arguments(__doc__, 30)
    if not shutil.which('veripb'): raise SystemExit('veripb is not on the PATH')
    t = Counter()
    with tempfile.TemporaryDirectory() as d:
        end = time.time() + args.seconds
        with Pool(args.workers) as pool:
            for c in pool.map(work, [(args.seed + i, end, d) for i in range(args.workers)]): t.update(c)
        for k in sorted(t): print(f'{k:65} {t[k]}')
        print('pigeonhole, n + 1 into n: nodes and proof KB, without and then with symmetry')
        for n in range(4,8):
            P = [[0]*(n+1) for _ in range(n+1)]; T = [[0]*n for _ in range(n)]; L = opb(P,T,False); row = []
            for g in ([tuple(range(n+1))], maps(P,P,True)):
                _,ev,st = search(P,T,False,g,[tuple(range(n))],1,False,False); o,M = proof(P,T,ev,len(L)); ok = check(L,o,d)
                t['NOT VERIFIED'] += not ok; row.append(f"{st['nodes']:6} {len(chr(10).join(o))/1024:8.1f}")
            print(n, *row)
    raise SystemExit(any(v for k,v in t.items() if 'NOT VERIFIED' in k or 'ACCEPTED' in k))
