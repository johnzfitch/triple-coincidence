"""Reconstruction, written 22 December 2026.
F4 weight arithmetic by the Racah-Speiser / Weyl numerator formula (exact, doubled coordinates).
Tensor squares, Casimirs, Dynkin index, and the grade-3 affine vacuum character."""
import itertools
from collections import Counter
from fractions import Fraction as F
from math import prod
# doubled coordinates: e_i -> 2, spinor weights -> +-1
short=[tuple(s*2 if j==i else 0 for j in range(4)) for i in range(4) for s in(1,-1)]+list(itertools.product((1,-1),repeat=4))
long_=[]
for i,j in itertools.combinations(range(4),2):
    for s,t in itertools.product((2,-2),repeat=2):
        v=[0]*4; v[i]=s; v[j]=t; long_.append(tuple(v))
roots=short+long_; assert len(roots)==48
dot=lambda x,y:F(sum(a*b for a,b in zip(x,y)),4)
simple=[(0,2,-2,0),(0,0,2,-2),(0,0,0,2),(1,-1,-1,-1)]
key=(1000,100,10,1)
rho2=(11,5,3,1)                      # 2*rho/... rho=(11/2,5/2,3/2,1/2) doubled
pos=[r for r in roots if dot(r,rho2)>0]; assert len(pos)==24
assert tuple(sum(c) for c in zip(*pos))==tuple(2*x for x in rho2)
add=lambda x,y:tuple(a+b for a,b in zip(x,y)); sub=lambda x,y:tuple(a-b for a,b in zip(x,y))
def refl(v,a):
    c=2*dot(v,a)/dot(a,a); return tuple(int(x-c*y) for x,y in zip(v,a))
W={rho2:1}; fr=[rho2]
while fr:
    n=[]
    for v in fr:
        for a in simple:
            w=refl(v,a)
            if w not in W: W[w]=-W[v]; n.append(w)
    fr=n
assert len(W)==1152
fund={'w1':(2,2,0,0),'w2':(4,2,2,0),'w3':(3,1,1,1),'w4':(2,0,0,0)}
for i,(k,v) in enumerate(fund.items()):
    assert [2*dot(v,a)/dot(a,a) for a in simple]==[int(i==j) for j in range(4)]
dim=lambda l:int(prod(dot(add(l,rho2),a)/dot(rho2,a) for a in pos))
C2=lambda l:dot(l,add(l,tuple(2*x for x in rho2)))
label=lambda l:tuple(int(2*dot(l,a)/dot(a,a)) for a in simple)
def decompose(ch):
    out={}
    for l in ch:
        if all(dot(l,a)>=0 for a in simple):
            m=sum(s*ch.get(sub(add(l,rho2),w),0) for w,s in W.items())
            if m: out[label(l)]=(m,dim(l))
    assert sum(m*d for m,d in out.values())==sum(ch.values()); return out
Z=(0,)*4
V=Counter(short); V[Z]=2
G=Counter(roots); G[Z]=4
def ten(a,b):
    c=Counter()
    for x,m in a.items():
        for y,n in b.items(): c[add(x,y)]+=m*n
    return c
def psi(a,k): return Counter({tuple(k*t for t in x):m for x,m in a.items()})
def comb(*ts,den):
    c=Counter()
    for s,t in ts:
        for x,m in t.items(): c[x]+=s*m
    assert all(m%den==0 for m in c.values()); return Counter({x:m//den for x,m in c.items() if m})
def sym2(a): return comb((1,ten(a,a)),(1,psi(a,2)),den=2)
def alt2(a): return comb((1,ten(a,a)),(-1,psi(a,2)),den=2)
def sym3(a): return comb((1,ten(ten(a,a),a)),(3,ten(psi(a,2),a)),(2,psi(a,3)),den=6)
def alt3(a): return comb((1,ten(ten(a,a),a)),(-3,ten(psi(a,2),a)),(2,psi(a,3)),den=6)
if __name__=="__main__":
    for n,l in [('26',fund['w4']),('52',fund['w1']),('273',fund['w3']),('1274',fund['w2']),
                ('w1+w4',add(fund['w1'],fund['w4'])),('2w1',add(fund['w1'],fund['w1'])),('2w4',add(fund['w4'],fund['w4']))]:
        print(n,'dim',dim(l),'C2',C2(l))
    for n,c in [('S2 V',sym2(V)),('L2 V',alt2(V)),('S3 V',sym3(V)),('L3 V',alt3(V)),('f4xV',ten(G,V)),('S2 f4',sym2(G)),('L2 f4',alt2(G)),('S3 f4',sym3(G))]:
        print(n,decompose(c))
    g3=comb((1,sym3(G)),(1,ten(G,G)),(1,G),den=1)
    d=decompose(g3); print('affine vacuum grade 3',sum(g3.values()),d); assert (0,0,0,1) not in d
    W273={}  # 273 x 26 contains 52 ?
    c273=alt2(V); c273.subtract(G); print('273xV',decompose(ten(Counter({k:v for k,v in c273.items() if v}),V)))
    print('Dynkin index of 26 (adjoint = h^v = 9):',F(26)*C2(fund['w4'])/52/2)
    print('c: k=9',F(52*9,18),' k=3',F(52*3,12),' f4,-5/2',F(-5,2)*52/(9-F(5,2)),' f4,-3',F(-3*52,6),' e6,-3',F(-3*78,9))
    print('Tits dims with J_0 of 26:',[a+52+b*26 for a,b in((0,0),(0,1),(3,3),(14,7))])
