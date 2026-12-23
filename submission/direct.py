"""Numerical cross-check. Direct exterior powers, without particle-hole transformation."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix, kron, eye
from scipy.sparse.linalg import LinearOperator, eigsh
if not __debug__:
    raise RuntimeError("Assertions required")
T=[]
for a,b in combinations(range(3),2):
    e=np.zeros((3,3)); e[a,b]=.5
    T.extend([e+e.T,1j*(e.T-e)])
T.extend([np.diag([1,-1,0])/2,np.diag([1,1,-2])/(2*np.sqrt(3))])
h=[np.kron(P,t) for t in T for P in (np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]))]
U=np.diag(np.exp(2j*np.pi*np.arange(3)/3))
W=np.vstack([np.eye(3),U])/np.sqrt(2)
P=W@W.conj().T
assert np.isclose(sum((2*np.trace(P@a))**2 for a in h),6)
assert np.isclose(sum(np.trace(P@a@(np.eye(6)-P)@a) for a in h),4)
basis=list(combinations(range(6),3))
def exterior(a):
    mat=np.zeros((20,20),complex)
    for j,state in enumerate(basis):
        for k,i in enumerate(state):
            rest=state[:k]+state[k+1:]
            for m in range(6):
                if m in rest:continue
                dest=tuple(sorted(rest+(m,)))
                mat[basis.index(dest),j]+=(-1)**(k+dest.index(m))*a[m,i]
    return csr_matrix(mat)
J=[]
for a in h:
    z=exterior(a)
    z=kron(z,eye(20))+kron(eye(20),z)
    J.append(z.tocsr())
S=sum(z@z for z in J)
assert np.max(abs(S.toarray().imag))<1.e-13
S=S.real.tocsr()
mu=(40+8*np.sqrt(10))/3
w,v=np.linalg.eigh(S.toarray())
assert abs(w[-1]-mu)<1.e-12 and w[-2]<20.00000001
u=v[:,-1]
V=np.stack([a@u for a in J])
assert np.linalg.norm(V@u)<1.e-11
assert np.linalg.norm(V.conj()@V.T-mu*np.eye(16)/16)<1.e-11
assert abs(np.linalg.norm(V.T@V)-mu/4)<1.e-11
print("Direct Slater, local Gram, escape norm passed")
# Work in the original two-copy basis with ordinary transpose on the right.
ops=[]
for z in J:
    sign=1 if np.max(abs(z.data.imag))<1.e-13 else -1
    if sign==-1: assert np.max(abs(z.data.real))<1.e-13
    ops.append((sign,z.real if sign==1 else z.imag))
def mv(v):
    X=v.reshape(400,400)
    Y=t/2*(S@X+(S@X.T).T)
    for sign,j in ops:
        Y+=sign*(1-t)*(j@(j@X).T).T
    return Y.ravel()
for t,ref in [(2/3,15.49653249),(.5,13.80676411)]:
    op=LinearOperator((160000,160000),matvec=mv,dtype=np.float64)
    val,vec=eigsh(op,k=1,which='LA',tol=1.e-11,v0=np.random.default_rng(42).normal(size=160000))
    assert ref<val[0]<ref+1.e-8
    assert np.linalg.norm(mv(vec[:,0])-val[0]*vec[:,0])<1.e-8
    print('direct pair t=%.6f maximum %.8f residual < 1e-8'%(t,val[0]))
# Explicit Wilson-Dirac matrix with zero exterior. Color multiplicity is three.
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1,-1])
beta=np.kron(Z,I)
for L in (1,2,3):
    V=L**3
    m=.2; r=.75
    D=np.kron(np.eye(V),(m+3*r)*beta).astype(complex)
    for i,sig in enumerate((X,Y,Z)):
        shift=np.diag(np.ones(L-1),1)
        t=np.kron(np.eye(L**i),np.kron(shift,np.eye(L**(2-i))))
        hop=np.kron(t,(-1j*np.kron(X,sig)-r*beta)/2)
        D+=hop+hop.conj().T
    val=np.linalg.eigvalsh(D)
    expected=(m+3*r)**2+1.5*(1+r*r)*(1-1/L)
    assert abs(np.mean(val**2)-expected)<1.e-11
    assert -3*np.sum(val[val<0])<=6*V*np.sqrt(expected)+1.e-10
print('Free shift, zero-extended links L=1,2,3 passed')
# Frame covariance up to the SU(3) center for generic traceless Hermitian pairs.
def frame(A,B):
    U=np.linalg.eigh(A)[1]
    M=U.conj().T@B@U
    z=np.exp(-1j*np.angle([M[0,1],M[1,2]]))
    U=U@np.diag([1,z[0],z.prod()])
    return U*np.exp(-1j*np.angle(np.linalg.det(U))/3)
rng=np.random.default_rng(97)
for _ in range(20):
    A,B=[sum(x*t for x,t in zip(rng.normal(size=8),T)) for k in range(2)]
    g=np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))[0]
    g[:,0]/=np.linalg.det(g)
    S=frame(g@A@g.conj().T,g@B@g.conj().T).conj().T@g@frame(A,B)
    assert np.linalg.norm(S-np.eye(3)*S[0,0])<1.e-11 and abs(S[0,0]**3-1)<1.e-11
print('Global frame covariance up to center: 20 numerical tests passed')
# Check color convention and Gaussian budget for the specified magnetic square.
fabc=np.array([[[-2j*np.trace((a@b-b@a)@c) for c in T] for b in T] for a in T])
assert abs((fabc**2).sum()-24)<1e-12
for L in (8,16,1000):
    site=20+3+4*(L+2)/3+12*np.sqrt(9+3*(1-1/L))
    assert (site<100)==(L in (8,16))
    print('Gaussian upper budget per site incl. F, nf=2 L=%d %.6f'%(L,site))
