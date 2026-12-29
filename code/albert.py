"""Written 22 December 2026 (new, not a reconstruction).
Float model of H3(O): product, L, D, trace form, 26-dim orthonormal basis of the traceless part."""
import numpy as np
def om():
    M=np.zeros((8,8,8)); M[0]=np.eye(8); M[:,0,:]=np.eye(8)
    for i in range(1,8): M[i,i]=0; M[i,i,0]=-1
    for i in range(1,8):
        a,b,c=i,(i%7)+1,((i+2)%7)+1
        for x,y,z in((a,b,c),(b,c,a),(c,a,b)): M[x,y,z]=1; M[y,x,z]=-1
    return M
O=om(); conj=np.diag([1.]+[-1]*7)
x,y=np.random.rand(2,8); p=np.einsum('i,j,ijk',x,y,O); assert abs(p@p-(x@x)*(y@y))<1e-12
def mat(v):
    X=np.zeros((3,3,8))
    for i in range(3): X[i,i,0]=v[i]
    for n,(i,j) in enumerate(((1,2),(2,0),(0,1))): X[i,j]=v[3+8*n:11+8*n]; X[j,i]=conj@X[i,j]
    return X
def vec(X): return np.concatenate([[X[i,i,0] for i in range(3)],X[1,2],X[2,0],X[0,1]])
def jp(a,b):
    A,B=mat(a),mat(b); P=np.einsum('ikx,kjy,xyz->ijz',A,B,O); Q=np.einsum('ikx,kjy,xyz->ijz',B,A,O); return vec((P+Q)/2)
E=np.eye(27); S=np.array([[jp(E[i],E[j]) for j in range(27)] for i in range(27)])
o=lambda a,b:np.einsum('i,j,ijk',a,b,S)
L=lambda a:np.einsum('i,ijk->kj',a,S)
one=np.r_[1,1,1,np.zeros(24)]; tr=lambda a:a[:3].sum(); T=lambda a,b:tr(o(a,b))
D=lambda a,b:L(a)@L(b)-L(b)@L(a)
st=lambda a,b:o(a,b)-tr(o(a,b))/3*one
N=lambda v:tr(o(o(v,v),v))/3-tr(v)*T(v,v)/2+tr(v)**3/6
rng=np.random.default_rng(1)
def r0():
    v=rng.normal(size=27); return v-tr(v)/3*one
def off(i,j,k=0):
    v=np.zeros(27); n={(1,2):0,(2,0):1,(0,1):2}[(i,j)]; v[3+8*n+k]=1; return v
