"""Random small graphs, and brute-force answers for them. Shared by the two prototypes."""
import argparse, os, time

def arguments(doc, seconds):
    a = argparse.ArgumentParser(description=doc)
    a.add_argument('--seconds', type=float, default=seconds)
    a.add_argument('--workers', type=int, default=max(1, (os.cpu_count() or 2) // 2))
    a.add_argument('--seed', type=int, default=7000)
    return a.parse_args()

def graph(n,r):
    t=r.randrange(5); E=set()
    if t==0: E={(i,(i+1)%n) for i in range(n)}
    elif t==1: a=r.randint(1,n-1); E={(i,j) for i in range(a) for j in range(a,n)}
    elif t==2:
        k=r.randint(1,max(1,n//2)); E={(i,j) for i in range(n) for j in range(i) if i%k==j%k}
    else:
        p=r.choice([.3,.5,.7]); E={(i,j) for i in range(n) for j in range(i) if r.random()<p}
    q=list(range(n)); r.shuffle(q)
    A=[[0]*n for _ in range(n)]
    for i,j in E:
        if i!=j: A[q[i]][q[j]]=A[q[j]][q[i]]=1
    return A

def maps(P,T,ind):
    n,m=len(P),len(T); out=[]; f=[]
    def go(i):
        if i==n: out.append(tuple(f)); return
        for t in range(m):
            if t in f: continue
            if all((T[f[j]][t]==P[j][i]) if ind else (T[f[j]][t]>=P[j][i]) for j in range(i)):
                f.append(t); go(i+1); f.pop()
    go(0); return out

def orbits(sols,AP,AT):
    idx={}; n=0
    for s in sols:
        if s in idx: continue
        for a in AP:
            x=tuple(s[i] for i in a)
            for b in AT: idx[tuple(b[v] for v in x)]=n
        n+=1
    return idx,n
