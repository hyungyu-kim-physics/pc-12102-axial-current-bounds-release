from math import sin, pi, sqrt, log, exp, acosh, ceil, prod
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

def audit_a():
    mu=(40+8*sqrt(10))/3
    print("A ratios:",6/mu,1-6/mu,1-3*pi*pi/256,1-3*mu/128)
    for L in range(1,33):
        G=[[Q(min(i,j)*(L+1-max(i,j)),L+1) for j in range(1,L+1)] for i in range(1,L+1)]
        zero=[0]*L
        for i in range(L):
            for j in range(L):
                assert 2*G[i][j]-(G[i-1] if i else zero)[j]-(G[i+1] if i+1<L else zero)[j]==(i==j)
        T=Q(L*(L+1)*(L+2),12)
        assert sum(map(sum,G))==T
        for n in (1,2,3,7):
            d=Q(2,n*(L+1))
            assert all(G[i][i]==d*n*sum(row) for i,row in enumerate(G))
            lengths=[n*j for j in range(1,L+1) for _ in range(L+1-j)]
            assert sum(lengths)==(L+1)*n*n*T*d
            assert sum(k*k for k in lengths)==(L+1)*n*n*T
    for k in range(1,6):
        def c(n):
            return sum(u*(u+5-2*i) for i,u in enumerate(n))-Q(sum(n)**2,6)
        assert max(c(v[::-1]) for v in combinations_with_replacement(range(2*k+1),6))==6*k*k+18*k
    L,n=1000,2
    d=2/(n*(L+1))
    h=(L+1)*(L+2)*sin(pi/(2*(L+1)))**2/128
    print("A interval vs revised spectral reference",h*(6+8*d),h*(6+18*d))

audit_a()
from math import log2, factorial
from itertools import product
# Count the occupation lattice explicitly on toy oscillator boxes.
for L in (1,2,3,4):
    w=[2*sin(j*pi/(2*L+2)) for j in range(1,L+1)]
    assert abs(prod(w)**2-L-1)<1.e-12
    for cutoff in (4,8,11):
        count=sum(sum((x+.5)*v for x,v in zip(n,w))<=cutoff
                  for n in product(*(range(1+int(cutoff/v)) for v in w)))
        assert count<=(cutoff+sum(w)/2)**L/factorial(L)/prod(w)
print('Occupation simplex sanity checks passed')
# E + free offset is budgeted at 100 V. Both cases use identical parameters.
for L,n in [(8,2),(16,2),(1000,2),(8,1)]:
    V=L**3
    p=16*V
    t=sin(pi/(2*L+2))
    H=((L+1)**2//4)/(L+1)
    b=2*n*((L+1)**2//4)/sqrt(3)
    assert b>n/(sqrt(3)*t*t)
    delta=0.01**2/2
    U=6+36/(n*(L+1))
    assert U<12.30481778
    old=(16/3)*n*n*V/t**2
    new=U*n*n*V*(L+1)*(L+2)/24
    print('L nf',L,n,'Cnew/Cold %.8f'%(new/old))
    for C in (old,new):
        E=100*V+C
        kappa=sqrt(p/delta)
        X=(kappa+1)*sqrt(E/(2*t*t))
        A=X+b
        Pi=sqrt(2*E*p/delta)
        phase=ceil(log2(2*A*Pi/pi+1))
        R=b+sqrt(2*E*H/delta)
        cells=ceil(2*R*sqrt(2*E/delta)/pi)
        B=(sqrt(E/delta)+sqrt(C))**2
        bits=ceil(log2(3*(B/p+1))-log2(L+1)/(2*L))
        print('Eprime %.8g X %.8g A %.8g phase %d cells %d invariant %d'%(E,X,A,phase,(cells-1).bit_length(),bits))
# Diagnostic only. Yao v2 (4.30) is a large-L approximation with the old row term.
for L,n in [(8,2),(16,2),(1000,2)]:
    V=L**3
    eta=0.01**2/2
    old=(16/3)*n*n*V/sin(pi/(2*L+2))**2
    new=(6+36/(n*(L+1)))*n*n*V*(L+1)*(L+2)/24
    def literal(C):
        E=100*V+C
        return log2(64*E*L**4/(pi*pi*eta)+32*sqrt(2)*n*sqrt(E)*L**3.5/(sqrt(3)*pi**3*sqrt(eta)))
    print('literal (4.30), L=%d %.6f -> %.6f (heuristic only)'%(L,literal(old),literal(new)))
# Verify rounded table entries independently at higher precision with SymPy.
from sympy import Rational as Rat, sin as sn, pi as PI, sqrt as root, ceiling, log as lg
for l,f,target in [(8,1,[47,33,20,46,32,19]), (8,2,[48,34,22,46,32,20]),
                   (16,2,[57,40,24,54,37,21]), (1000,2,[110,72,35,107,69,32])]:
    v=l**3; p=16*v; z=sn(PI/(2*l+2)); h=Rat((l+1)**2//4,l+1)
    shift=2*f*((l+1)**2//4)/root(3)
    data=[]
    for c in (Rat(16,3)*f*f*v/z**2, (6+Rat(36,f*(l+1)))*f**2*v*(l+1)*(l+2)/24):
        e=c+100*v
        xx=(root(20000*p)+1)*root(e/(2*z**2))
        freq=root(40000*e*p)
        inv=(root(20000*e)+root(c))**2
        vals=[1+2*(xx+shift)*freq/PI,2*(shift+root(40000*e*h))*root(40000*e)/PI,3*(1+inv/p)/(l+1)**Rat(1,2*l)]
        data.extend(int(ceiling((lg(value)/lg(2)).evalf(50))) for value in vals)
    assert data==target
print('Recalculated all 24 rounded table entries with 50-digit evaluation PASS')
