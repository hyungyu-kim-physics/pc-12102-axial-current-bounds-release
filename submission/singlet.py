"""Direct exterior minors vs. transition density for line color averaging.
Numerical stress tests supplement the analytic proof. No quadrature claim.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from itertools import combinations
if not __debug__:raise RuntimeError("assertions required")
rng=np.random.default_rng(12102)
U=np.diag(np.exp(2j*np.pi*np.arange(3)/3))
I=np.eye(3)
bas=list(combinations(range(6),3))
def vec(v):
    W=np.vstack((I,v))/np.sqrt(2)
    return np.array([np.linalg.det(W[list(j),:]) for j in bas])
def ext(h): # derivative of minors of I+t h at zero, column by column
    eye=np.eye(6)
    Z=np.zeros((20,20),complex)
    for i,r in enumerate(bas):
        for j,c in enumerate(bas):
            for k in range(3):
                A=eye[np.ix_(r,c)].astype(complex)
                A[:,k]=h[list(r),c[k]]
                Z[i,j]+=np.linalg.det(A)
    return Z
# Traceless generators from Hermitian basis, including the imaginary ones.
T=[np.diag([1,-1,0])/2,np.diag([1,1,-2])/np.sqrt(12)]
for a,b in combinations(range(3),2):
    E=np.outer(I[a],I[b])
    T.extend([(E+E.T)/2,1j*(E-E.T)/2])
J=np.stack([ext(np.kron(p,t)) for p in ([[0,1],[1,0]],[[0,-1j],[1j,0]]) for t in T])
S=np.sum(J@J,axis=0)
u=vec(U)
def near(a,b):
    assert np.allclose(a,b,atol=2e-9,rtol=2e-9),(a,b)
def test(V):
    v=vec(V)
    z=u.conj()@v
    near(z,np.linalg.det((I+U.conj().T@V)/2))
    near(z.imag,0)
    j=u.conj()@J@v
    sj=u.conj()@S@v
    # Two spectators per copy. Unnormalized two-copy matrix elements.
    for d in (.5,2/3):
        lhs=(4-2*d)*(j@j)*z*z+2*d*sj*z**3
        assert abs(lhs.imag)<2e-10 and lhs.real>=(6+8*d)*z.real**4-1e-10
    if abs(z)<1e-7:return
    B=np.linalg.inv(I+U.conj().T@V)
    H=-1j*(B-.5*I); near(H,H.conj().T)
    r=np.trace(H@H).real; a=np.trace(H).real**2
    M=6+8*r-8*abs(np.trace(H@U.conj().T))**2/3
    V2=8-4*a+4*np.trace(H@U@H@U.conj().T).real/3
    near(4*(j@j)/z**2,M)
    near(2*(sj/z-(j@j)/z**2),V2)
    for d in (0,1/10,.5,2/3):
        assert M+d*V2>=6+8*d+min(4+4*d/3,8-32*d/3)*r-1e-8
test(U)
for _ in range(256):
    g=np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]
    g[:,0]/=np.linalg.det(g)
    test(g@U@g.conj().T)
# Negative determinant at a cyclic permutation. Zero on a path to that permutation.
P=np.roll(I,1,axis=0)
v=P@U@P.T
near(u.conj()@vec(v),-1/8)
test(v)
# Continuous route from identity to a cyclic permutation, via Rodrigues.
n=np.ones(3)/np.sqrt(3)
K=np.array([[0,-1,1],[1,0,-1],[-1,1,0]])/np.sqrt(3)
def rotate(t):
    R=np.cos(t)*I+(1-np.cos(t))*np.outer(n,n)+np.sin(t)*K
    return R@U@R.T
a,b=0,2*np.pi/3
for _ in range(60):
    m=(a+b)/2
    if (u.conj()@vec(rotate(m))).real>0:a=m
    else:b=m
near(u.conj()@vec(rotate(m)),0)
test(rotate(m))
print("Line singlet: 256 rotations, identity, negative and singular overlaps PASS")
# Direct two-copy singlet projection via total-color Casimir.
# Each 3-particle spectator is contained in 3^tensor3, with max p+q <=3.
from scipy.sparse import eye,kron
def lifted(ops):
    return [(kron(x,eye(20))+kron(eye(20),x)).tocsr() for x in ops]
charges=lifted([ext(np.kron(np.eye(2),t)) for t in T])
def act(a,v):
    return a@v+(a@v.T).T
def cas(v):
    return sum(act(a,act(a,v)) for a in charges)
# For one spectator the color content is singlets and octets only.
spec=sorted({(p*p+q*q+p*q+3*p+3*q)/3 for p in range(9) for q in range(9-p)
             if (p-q)%3==0 and p+q>0}, reverse=True)
v=np.outer(np.kron(u,u),np.kron(u,u))
x=v.copy()
for c in spec:x-=cas(x)/c
norm=lambda a:np.sqrt(np.vdot(a,a).real)
near(np.vdot(x,x),np.vdot(x,v))
assert norm(x)>1.e-4
x/=norm(x)
assert max(norm(act(a,x)) for a in charges)<1.e-9
LJ=lifted(J)
for d in (.5,2/3):
    result=sum(d/2*(norm(A@x)**2+norm(A@x.T)**2)+(1-d)*np.vdot(A@x,(A@x.T).T).real for A in LJ)
    assert 6+8*d < result < (13.80676412 if d==.5 else 15.49653250)
    print('Projected two-copy Slater, d=%.6f normed energy %.8f'%(d,result))
