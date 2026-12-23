"""Exact finite checks supporting sections 3-5 and Appendix A."""
from fractions import Fraction as F
from itertools import product
from sympy import symbols, sqrt, simplify, summation, pi, sin, limit, oo, expand

if not __debug__:
    raise RuntimeError("Assertions required")
L,z,w=symbols("L z w",positive=True,integer=True)
T=L*(L+1)*(L+2)/12
row=summation(w*(L+1-z)/(L+1),(w,1,z))+summation(z*(L+1-w)/(L+1),(w,z+1,L))
assert simplify(row-z*(L+1-z)/2)==0
assert simplify(summation(row,(z,1,L))-T)==0
assert simplify(summation(z*(L+1-z)/(L+1),(z,1,L))-2*T/(L+1))==0
mu=(40+8*sqrt(10))/3
s=sin(pi/(2*(L+1)))
old=25/(3*s**2)
gf=mu*T/(2*L)
assert simplify(mu/(8*s**2)/old-(5+sqrt(10))/25)==0
assert simplify(limit(gf/old,L,oo)-pi**2*(5+sqrt(10))/300)==0
assert simplify(F(16,3)*T/(2*L)-2*(L+1)*(L+2)/9)==0
print("Symbolic row, total, trace, trial coefficient and both ratios verified")
# Invert K against each column by rational elimination independent of closed form.
for n in range(1,33):
    G=[]
    for j in range(n):
        d=[F(2)]*n
        b=[F(int(i==j)) for i in range(n)]
        for i in range(1,n):
            d[i]-=1/d[i-1]
            b[i]+=b[i-1]/d[i-1]
        b[-1]/=d[-1]
        for i in reversed(range(n-1)):
            b[i]=(b[i]+b[i+1])/d[i]
        G.append(b)
    t=sum(map(sum,G))
    tr=sum(G[i][i] for i in range(n))
    assert t==F(n*(n+1)*(n+2),12) and tr/t==F(2,n+1)
    for i,j in product(range(n),repeat=2):
        assert G[i][j]==F((min(i,j)+1)*(n-max(i,j)),n+1)>0
    x=[i*i-3*i+1 for i in range(n)]
    assert 2*sum(G[i][j]*(x[i]**2-x[i]*x[j]) for i,j in product(range(n),repeat=2))==sum(G[i][j]*(x[i]-x[j])**2 for i,j in product(range(n),repeat=2))
    for nf in range(1,7):
        assert (tr/(nf*t)==1)==(n==nf==1)
    if n>1:
        assert (1-tr/t)/32>=F(1,96)
print("Rational elimination L=1..32, product-state ratios nf=1..6, off-diagonal weights verified")
# Check operator identities in the free algebra, retaining the order of products.
x,y=symbols('x y',commutative=False)
assert expand(2*(x*x+y*y)-(x-y)**2-(x+y)**2)==0
assert expand((x+y)**2-(x-y)**2-2*(x*y+y*x))==0
assert 20<mu<22
assert F(3,4)*mu < mu-(mu-20)/32
assert F(1,16)/2==F(1,32)
print("Pair square identities and gap constants verified. No full pair diagonalization.")
# In alpha1 eigenbasis, choose alpha2=X. Labels use 2*sqrt(3)*T8.
weights=[sign*t for sign in (1,-1) for spectator in range(2) for t in (1,1,-2)]
occupied=[j for j,t in enumerate(weights) if t>0]
assert len(occupied)==6 and sum(weights[j] for j in occupied)==8
assert all((j+6)%12 not in occupied for j in occupied)
assert sum(weights[j]**2 for j in occupied)==12
print("Aligned Cartan trial: 6 occupied modes, J1^8=4/sqrt(3), squared J2^8 action=1")
# Revised spectral and row comparisons. Test the strict sign and finite exceptions.
assert simplify(mu/8/(F(16,3))-3*mu/128)==0
assert simplify(limit(6*(L+1)*(L+2)*s**2/128,L,oo)-3*pi**2/256)==0
assert 6*F(3,128)==F(9,64)
for n in range(1,40):
    # K times ones is constant only at L=1,2
    assert (len({2-int(i>0)-int(i<n-1) for i in range(n)})==1)==(n<=2)
    for nf in range(1,10):
        d=F(2,nf*(n+1))
        assert (d==1)==(n*nf==1)
        if d==1:continue
        assert min(4+4*d/3,8-32*d/3)>=F(8,9)
        # Each direction has 2k triplets of each sign
        for k in (nf,n*nf):
            assert max(F(p*p+q*q+p*q+3*(p+q),3) for p,q in ((i,2*k-i) for i in range(2*k+1)))==F(4*k*k,3)+2*k
assert mu*F(2,5)<6+8*F(2,5) # site-wise singlets, L=4
print("Revised constants, grouped benchmark and one-flavor site constraint counterexample PASS")
