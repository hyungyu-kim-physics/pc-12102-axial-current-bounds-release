"""Numerical checks for Section 9. Analytic optimality is proved in the note."""
import numpy as np
if not __debug__:
    raise RuntimeError("Assertions required")
I=np.eye(3)
U=np.diag(np.exp(2j*np.pi*np.arange(3)/3))
Q=np.block([[0*I,U.conj().T],[U,0*I]])
P=np.kron((np.eye(6)+Q)/2,np.eye(2))
colors=[]
for i,j in ((0,1),(1,2),(0,2)):
    e=np.outer(I[i],I[j])
    colors.extend([(e+e.T)/2,(e-e.T)/(2j)])
colors.extend([np.diag([1,-1,0])/2,np.diag([1,1,-2])/(2*np.sqrt(3))])
h=np.array([np.kron(np.kron(a,t),np.eye(2)) for a in (np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]])) for t in colors])
def means(d):
    return np.einsum('ij,aji->a',d,h).real
def near(x,y):
    np.testing.assert_allclose(x,y,rtol=1e-11,atol=1e-11)
near(np.einsum('aij,bji->ab',h,h),2*np.eye(16))
near(P@P,P)
m=means(P)
near(m@m,6)
rng=np.random.default_rng(12102)
for _ in range(64):
    q,_=np.linalg.qr(rng.normal(size=(12,12))+1j*rng.normal(size=(12,12)))
    d=(q*rng.random(12))@q.conj().T
    b=2*np.linalg.norm(d-np.eye(12)/2)**2
    assert means(d)@means(d) <= b+1e-11 and b<=6+1e-11
for L in (1,2,3,8):
    K=2*np.eye(L)-np.eye(L,k=1)-np.eye(L,k=-1)
    for nf in (1,2,4):
        for g in (-1.25,0.5):
            J=np.tile(nf*m,(L,1))
            A=np.linalg.solve(K,g*J)
            C0=g*g*nf*nf*L**3*(L+1)*(L+2)/24
            near(L**2*np.sum(A*(K@A/2-g*J)),-6*C0)
print("Section 9: mean-current witness, 64 density matrices and 24 field minima PASS")
