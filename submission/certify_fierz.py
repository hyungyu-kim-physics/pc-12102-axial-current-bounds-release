"""Exact Fierz certificate, alternate construction; requires SymPy."""
from collections import defaultdict,Counter
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Disable optimization.")
import sympy as sp
import itertools
def hop(s,i,j):
    if not(s>>j&1) or (s>>i&1): return s,0
    t=s^(1<<j)
    return t^(1<<i),(-1)**((s% (1<<j)).bit_count()+(t% (1<<i)).bit_count())
def idx(h,r,c):return 6*h+3*r+c
def sector(s):
    return tuple(sum((s>>i)&1 for i in range(12) if test(i)) for test in
        [lambda i:i<6,lambda i:i//3%2==0,lambda i:i%3==0,lambda i:i%3==1,lambda i:i%3==2])
blocks=defaultdict(list)
for s in range(4096):blocks[sector(s)].append(s)
terms=[]
for h,r,t,a,b in itertools.product(range(2),range(2),range(2),range(3),range(3)):
    for k,c,d in [(3,b,a),(-1,b,b)]:
        terms.append((k,idx(h,r,a),idx(1-h,r,b if k==3 else a),idx(1-h,t,c),idx(h,t,d)))
polys=Counter()
sizes=Counter()
z=sp.Symbol('z')
byN=defaultdict(set)
for key,states in blocks.items():
    n=len(states);sizes[n]+=1;M=sp.zeros(n)
    for j,s in enumerate(states):
        for k,i1,i2,i3,i4 in terms:
            u,p=hop(s,i3,i4)
            if p:
                v,q=hop(u,i1,i2)
                if q:M[states.index(v),j]+=k*p*q
    assert M==M.T
    for f,e in sp.factor_list(M.charpoly(z).as_expr(),z)[1]:
        polys[f]+=e
        byN[sum(key[2:])].add(f)
assert sum(sizes.values())==1295 and max(sizes)==32 and len(polys)==33
print("blocks by size", sorted(sizes.items()))
print(sum(sp.degree(f,z)*m for f,m in polys.items()))
top=z**2-80*z+960
assert polys[top]==1 and top in byN[6]
assert sum(sp.degree(f,z)*m for f,m in polys.items())==4096
for f in polys:
    if f!=top:assert all(v>0 for v in sp.Poly(f.subs(z,z+60),z).all_coeffs()), f
print(sum(sizes.values()),'certified')

# Canonical full spectrum for comparison across both constructions.
print("spectrum", sorted((tuple(map(int, sp.Poly(f,z).all_coeffs())),m) for f,m in polys.items()))
