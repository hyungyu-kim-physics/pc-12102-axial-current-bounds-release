"""Independent exact spin reduction. Python 3.12+, standard library only."""
from math import comb, isqrt
from fractions import Fraction as F
from itertools import product
from collections import Counter
if not __debug__: raise RuntimeError("Assertions required")
def mult(n,j): # j = twice the spectator spin
    def weight(j):
        if (n+j)%2: return 0
        a=(n+j)//2
        return comb(3,a)*comb(3,n-a) if 0<=a<=3 and 0<=n-a<=3 else 0
    return weight(j)-weight(j+2)
def c(j): return F(j*(j+2),4)
dims=Counter()
byN=Counter()
winners=[]
singlets=[]
rest=Counter()
for a,b,j,k in product(range(7),range(7),range(4),range(4)):
    copies=mult(a,j)*mult(b,k)
    if not copies: continue
    for t in range(abs(j-k),j+k+1,2):
        U=3*(a+b)-a*b+2*(c(j)+c(k)-c(t))
        d=copies*(t+1)
        dims[a,b]+=d
        byN[a+b]=max(byN[a+b],U)
        if U>20: winners.append((a,b,j,k,t,d,U))
        else: rest[U]+=d
        if a+b==6 and a>=3 and t==0: singlets.append((a-3,j,k,copies,U))
assert all(dims[a,b]==comb(6,a)*comb(6,b) for a,b in product(range(7),repeat=2))
assert len(winners)==1 and winners[0][5]==1
print("dimension",sum(dims.values()),"upper bounds by N",[int(byN[i]) for i in range(13)])
print('exceptional (n0,n1,2s0,2s1,2s,dim,U)',winners)
print('remaining upper bound',max(rest))
# Wedge^a(3 x 2) is multiplicity free under SU3 x SU2.
# For N=6 each complementary pair of matching spins contains one double singlet.
weights=Counter(m for m,j,k,copies,U in singlets)
assert all(j==k for m,j,k,copies,U in singlets)
print('double-singlet counts by nonnegative orbital weight',weights)
spins=[m for m in weights for _ in range(weights[m]-weights[m+1])]
assert len(spins)==2
u,v=sorted([U for m,j,k,copies,U in singlets if m==0],reverse=True)
lo,hi=sorted(2*h*(h+1) for h in spins)
p=F(winners[0][2]+1,comb(6,3))
q=lo+(hi-lo)*p
r=lo+hi-q
off2=q*r-lo*hi
assert off2.denominator==1 and isqrt(int(off2))**2==off2
A,B,C=3*u-q,-isqrt(int(off2)),3*v-r
T,D=A+C,A*C-B**2
print('orbital spins',spins,'overlap squared',p,'3S',int(A),B,int(C))
print('charpoly z^2 -',T,'z +',D,'discriminant',T*T-4*D)
assert A>3*max(rest) and B!=0
print('norm',(float(T)+float(T*T-4*D)**.5)/6)
# Dirichlet vs forward-link-only stiffness, exact rational test.
for L in range(1,11):
    for missing in [0,1]:
        def G(i,j):
            return L+1-max(i,j) if missing else F(min(i,j)*(L+1-max(i,j)),L+1)
        for i,j in product(range(1,L+1),repeat=2):
            assert (2-int(missing and i==1))*G(i,j)-(i>1)*G(i-1,j)-(i<L)*G(i+1,j)==(i==j)
        if L==1:print('L=1 missing',missing,'D/g^2/S',G(1,1)/2)
