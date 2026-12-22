"""Exact refutation of distance patterns (integers and fractions only, no floating point).

A pattern is a string of class labels for the pairs (0,1),(0,2),(1,2),(0,3),(1,3),(2,3),...
Suppose points of the plane, no 3 collinear and no 4 concyclic, realise it, with squared distance z_c in class c.
We keep, degree by degree, a space V[d] of integer forms in the z_c that must vanish for that configuration:
  start : the 3x3 minors of the Gram matrix of the points (planar points: rank 2);
  up    : f in V[d]  =>  z_c * f in V[d+1];
  down  : h * g in V[d] and h is nonzero for the configuration  =>  g in V[d - deg h].
The nonzero h used: z_c;  z_a - z_b (different classes);  z_a + z_b, z_a + z_b + z_c;  16*area^2 of each triple (not collinear);
and for each quadruple 2(xy+yz+zx)-x^2-y^2-z^2 with x,y,z the three products of opposite squared distances
(it vanishes exactly when the four points are concyclic or collinear, by Ptolemy).
If V[0] contains a nonzero constant, the pattern is impossible.

usage: python refute.py n patterns.txt log_prefix part parts [seconds]
"""
import sys,os,time
from fractions import Fraction as Q
from itertools import combinations as C
from math import gcd
def idx(i,j):
    if i>j:i,j=j,i
    return j*(j-1)//2+i
def padd(a,b,s=1):
    r=dict(a)
    for m,c in b.items():
        r[m]=r.get(m,0)+s*c
        if r[m]==0: del r[m]
    return r
def pmul(a,b):
    r={}
    for m,c in a.items():
        for n,d in b.items():
            k=tuple(x+y for x,y in zip(m,n)); r[k]=r.get(k,0)+c*d
    return {k:v for k,v in r.items() if v}
def monos(k,d):
    if k==1: return [(d,)]
    return [(i,)+r for i in range(d,-1,-1) for r in monos(k-1,d-i)]
def norm(p):
    if not p: return p
    g=0
    for c in p.values(): g=gcd(g,c)
    m=max(p); s=1 if p[m]>0 else -1
    return {k:s*v//g for k,v in p.items()}
class Space:
    """row-reduced subspace of forms of one degree; integer rows, pivot = largest monomial"""
    def __init__(s): s.rows={}
    def reduce(s,p):
        p=dict(p)
        while True:
            c=[m for m in p if m in s.rows]
            if not c: return norm(p)
            m=max(c); r=s.rows[m]; a,b=p[m],r[m]; g=gcd(a,b); a//=g; b//=g
            q={k:v*b for k,v in p.items()}
            for k,v in r.items():
                w=q.get(k,0)-a*v
                if w: q[k]=w
                else: q.pop(k,None)
            p=norm(q)
    def add(s,p):
        p=s.reduce(p)
        if not p: return False
        m=max(p); s.rows[m]=p
        for k in list(s.rows):
            if k!=m and m in s.rows[k]:
                r=s.rows.pop(k); r2=s.reduce(r); s.rows[max(r2)]=r2
        return True
def system(pat,n,origins):
    c=[int(x,16) for x in pat]; k=max(c)+1
    e=[tuple(int(i==j) for i in range(k)) for j in range(k)]
    z=lambda i,j:{e[c[idx(i,j)]]:1} if i!=j else {}
    gens=[]
    seen=set()
    def put(L,p):
        p=norm(p); t=tuple(sorted(p.items()))
        if p and t not in seen: seen.add(t); L.append(p)
        return p
    for o in origins:
        R=[i for i in range(n) if i!=o]
        g={(i,j):padd(padd(z(o,i),z(o,j)),z(i,j),-1) for i in R for j in R}
        for A in C(R,3):
            for B in C(R,3):
                if B<A: continue
                d={}
                for s,(x,y,w) in ((1,(0,1,2)),(1,(1,2,0)),(1,(2,0,1)),(-1,(0,2,1)),(-1,(1,0,2)),(-1,(2,1,0))):
                    d=padd(d,pmul(pmul(g[A[0],B[x]],g[A[1],B[y]]),g[A[2],B[w]]),s)
                put(gens,d)
    nz=[]; bad=False; seen2=set()
    for i in range(k): nz.append({e[i]:1})
    for i,j in C(range(k),2): nz.append({e[i]:1,e[j]:-1}); nz.append({e[i]:1,e[j]:1})
    for i,j,l in C(range(k),3): nz.append({e[i]:1,e[j]:1,e[l]:1})
    def heron(x,y,w):
        s=padd(padd(pmul(x,y),pmul(y,w)),pmul(w,x)); s={m:2*v for m,v in s.items()}
        for t in (x,y,w): s=padd(s,pmul(t,t),-1)
        return s
    for a,b,d in C(range(n),3):
        p=norm(heron(z(a,b),z(b,d),z(a,d))); 
        if not p: return gens,None,k
        if p not in nz: nz.append(p)
    for a,b,d,f in C(range(n),4):
        p=norm(heron(pmul(z(a,b),z(d,f)),pmul(z(a,d),z(b,f)),pmul(z(a,f),z(b,d))))
        if not p: return gens,None,k
        if p not in nz: nz.append(p)
    return gens,nz,k
def decide(pat,n,Dmax,origins):
    """True only if the pattern is proved impossible (a nonzero constant would have to vanish)."""
    gens,nz,k=system(pat,n,origins)
    if nz is None: return True,None,k
    V=[Space() for _ in range(Dmax+1)]
    for g in gens:
        if g: V[sum(next(iter(g)))].add(g)
    mon=[monos(k,d) for d in range(Dmax+1)]; e=mon[1]
    ch=True
    while ch:
        ch=False
        for d in range(Dmax):
            for r in list(V[d].rows.values()):
                for x in e: ch|=V[d+1].add(pmul(r,{x:1}))
        if V[0].rows: return True,V,k
        for h in nz:
            dh=sum(next(iter(h)))
            for d in range(Dmax,dh-1,-1):
                if len(V[d].rows)==0 or len(V[d-dh].rows)==len(mon[d-dh]): continue
                # kernel of g -> h g mod V_d
                piv={}
                for m in mon[d-dh]:
                    w={('v',)+t:Q(v) for t,v in pmul(h,{m:1}).items()}
                    w=redq(w,V[d]); w[('t',)+m]=Q(1)
                    while True:
                        ks=[t for t in w if t[0]=='v']
                        if not ks: break
                        t=max(ks)
                        if t not in piv: piv[t]=w; w=None; break
                        f=w[t]/piv[t][t]
                        for a,b in piv[t].items():
                            q=w.get(a,0)-f*b
                            if q: w[a]=q
                            else: w.pop(a,None)
                    if w:
                        L=1
                        for v in w.values(): L=L*v.denominator//gcd(L,v.denominator)
                        if V[d-dh].add({t[1:]:int(v*L) for t,v in w.items()}): ch=True
            if V[0].rows: return True,V,k
    return False,V,k
def redq(w,S):
    while True:
        c=[t for t in w if t[1:] in S.rows]
        if not c: return w
        t=max(c); r=S.rows[t[1:]]; f=w[t]/r[t[1:]]
        for a,b in r.items():
            a=('v',)+a; q=w.get(a,0)-f*b
            if q: w[a]=q
            else: w.pop(a,None)
def refuted(s,n):
    for D,org in ((4,[n-1]),(4,range(n)),(5,range(n)),(6,range(n))):
        if decide(s,n,D,org)[0]: return D
    return 0
if __name__=='__main__':
    n,f,o,a,b=int(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); lim=float(sys.argv[6]) if len(sys.argv)>6 else 1e9
    log=f"{o}_{a}.txt"; done={l.split()[0] for l in open(log)} if os.path.exists(log) else set()
    L=open(f).read().split()[a::b]; t=time.time(); new=0
    with open(log,'a') as w:
        for s in L:
            if s in done: continue
            r=refuted(s,n); w.write(f"{s} {'refuted degree '+str(r) if r else 'NOT REFUTED'}\n"); w.flush(); new+=1
            if time.time()-t>lim: break
    # the verdict is read back from the whole log, including lines of earlier runs
    ok=set(); bad=set()
    for l in open(log):
        x=l.split(None,1); (ok if x[1].startswith('refuted degree') else bad).add(x[0])
    miss=[s for s in L if s not in ok]
    print(f"part {a}: new {new}, listed {len(L)}, refuted {len(L)-len(miss)}, NOT REFUTED {len(bad&set(L))}, pending {len([s for s in miss if s not in bad])}, {time.time()-t:.0f} s")
    print('COMPLETE: every listed pattern is refuted' if not miss else 'INCOMPLETE'); sys.exit(bool(miss))
