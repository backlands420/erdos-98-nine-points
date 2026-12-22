"""Control: patterns that really occur inside the exact examples of check98.py must not be in the refuted lists."""
import itertools as I, check98 as C
def rel(t):
    m={}; return tuple(m.setdefault(x,len(m)) for x in t)
def pairs(n): return [(i,j) for j in range(n) for i in range(j)]
def orbit(c,n):
    P=pairs(n); ix={}
    for k,(i,j) in enumerate(P): ix[i,j]=ix[j,i]=k
    return {rel([c[ix[p[i],p[j]]] for i,j in P]) for p in I.permutations(range(n))}
words=lambda f: {tuple(map(int,s)) for s in open(f).read().split()}
d2=lambda p,q:((p[0]-q[0])*(p[0]-q[0])+(p[1]-q[1])*(p[1]-q[1])).v
no5,no6,yes6=words('refuted5.txt'),words('refuted6.txt'),words('survivors6.txt')
for n in (5,6):
    real=set()
    for P in (C.P5,C.P6,C.P7,C.P8,C.P9,C.P10,C.P12):
        for S in I.combinations(P,n):
            t=rel([d2(S[i],S[j]) for i,j in pairs(n)])
            if max(t)<6: real.add(t)
    bad=miss=0
    for t in real:
        o=orbit(t,n); bad+=bool(o&(no5 if n==5 else no6)); miss+=(n==6 and not o&yes6)
    print(n,'points: real labelled patterns with at most 6 classes',len(real),' wrongly refuted',bad,' missing from survivors6.txt' if n==6 else '',miss if n==6 else '')
