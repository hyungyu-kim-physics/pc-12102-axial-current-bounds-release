"""Python 3 with NumPy, SciPy and SymPy. No input files."""
if not __debug__:
    raise RuntimeError("Verification requires Python assertions. Disable optimization.")
import numpy as np
from scipy.sparse import csr_matrix, kron, eye
from collections import defaultdict,Counter
import sympy as sy
I=csr_matrix([[1,0],[0,1]],dtype=np.int64)
P=csr_matrix([[1,0],[0,-1]],dtype=np.int64)
a=csr_matrix([[0,1],[0,0]],dtype=np.int64)
# Each six-mode block is one spectator copy. Even bilinears need no inter-copy sign.
def annih(i):
    c=csr_matrix([[1]],dtype=np.int64)
    for k in range(6):c=kron(c,P if k<i else a if k==i else I,format='csr')
    return c
c=[annih(i) for i in range(6)]
E=np.eye(3,dtype=np.int64)
gen=[(3,np.diag([1,-1,0])),(1,np.diag([1,1,-2]))]
for j,k in [(0,1),(0,2),(1,2)]:
    A=np.outer(E[j],E[k])
    gen.extend([(3,A+A.T),(-3,A-A.T)])
M=csr_matrix((4096,4096),dtype=np.int64)
Id=eye(64,dtype=np.int64,format='csr')
for D in (np.array([[0,1],[1,0]]),P.toarray()):
    for weight,T in gen:
        q=np.kron(D,T)
        B=sum(int(q[i,j])*(c[i].T@c[j]) for i,j in zip(*np.nonzero(q)))
        J=kron(B,Id,format='csr')+kron(Id,B,format='csr')
        M=M+weight*(J@J)
assert (M-M.T).nnz==0 and np.all(M.data%4==0)
M.data//=4
groups=defaultdict(list)
def key(s):
    b=list(map(int,format(s,'012b')))
    return (sum(b[:6]),sum(b[:3]+b[6:9])%2,*(sum(b[j::3]) for j in range(3)))
for s in range(4096):groups[key(s)].append(s)
assert all(key(i)==key(j) for i,j in zip(*M.nonzero()))
z=sy.Symbol('z')
p=z**2-80*z+960
factors=Counter()
for k,idx in groups.items():
    B=sy.Matrix(M[idx,:][:,idx].toarray().tolist())
    for f,e in sy.factor_list(B.charpoly(z).as_expr(),z)[1]:
        factors[f]+=e
        if f==p:
            print("exceptional block",k,len(idx))
            assert sum(k[2:])==6
        else:assert all(t>0 for t in sy.Poly(f.subs(z,z+60),z).all_coeffs())
assert factors[p]==1 and sum(sy.degree(f,z)*m for f,m in factors.items())==4096
assert len(groups)==804 and max(map(len,groups.values()))==44 and len(factors)==33
assert sum(M.diagonal())==98304 and sum((M@M).diagonal())==2654208
print(len(groups),max(map(len,groups.values())),len(factors))
print("trace and trace of square",sum(M.diagonal()),sum((M@M).diagonal()))
print("certified maximum of S",(40+8*sy.sqrt(10))/3)

# Canonical full spectrum for comparison across both constructions.
print("spectrum", sorted((tuple(map(int, sy.Poly(f,z).all_coeffs())),m) for f,m in factors.items()))
