"""Non-truncated-cosine EPR diagonalisation for the five CSDTC junctions."""
import numpy as np, scipy.linalg as sl
from scipy.sparse.linalg import LinearOperator, eigsh
h,e=6.62607015e-34,1.602176634e-19
EJ=np.array([26.7,26.6,55.2,55.2,11.9])*1e-9/(4*np.pi*e)/1e9
def spectrum(f,z,N,EJ=EJ):
    """f: mode frequencies (GHz, any number of modes); z: ZPF rows per junction, columns per mode.
    EJ: junction energies (GHz), default EJ.
    N: Fock cutoff, one int for every mode or a list with one cutoff per mode.
    Returns the lowest two excitations, the next two, and ZZ (kHz) of the two lowest."""
    f=np.asarray(f,float); z=np.asarray(z,float); n=len(f)
    Ns=[N]*n if np.isscalar(N) else list(N)
    def ops(k):
        w,v=np.linalg.eigh(np.diag(np.sqrt(np.arange(1,k+4)),1)+np.diag(np.sqrt(np.arange(1,k+4)),-1))
        return w,v
    X,X2,E=[],[],[[None]*n for _ in range(len(z))]
    for i,k in enumerate(Ns):
        w,v=ops(k)
        X.append(((v*w)@v.T)[:k,:k]); X2.append(((v*w*w)@v.T)[:k,:k])
        for j in range(len(z)): E[j][i]=((v*np.exp(1j*z[j,i]*w))@v.T)[:k,:k]
    shape=tuple(Ns); D=sum(f[i]*np.arange(Ns[i]).reshape([Ns[i] if k==i else 1 for k in range(n)]) for i in range(n))
    Q=sum(EJ[j]*np.outer(z[j],z[j]) for j in range(len(z)))
    def ap(M,p,i): return np.moveaxis(np.tensordot(M,p,axes=([1],[i])),0,i)
    def mv(x):
        p=x.real.reshape(shape); out=D*p+EJ.sum()*p
        for i in range(n):
            out-=.5*Q[i,i]*ap(X2[i],p,i)
            t=ap(X[i],p,i)
            for j in range(i+1,n): out-=Q[i,j]*ap(X[j],t,j)
        for j in range(len(z)):
            t=p
            for i in range(n): t=ap(E[j][i],t,i)
            out-=EJ[j]*t.real
        return out.ravel()
    size=int(np.prod(Ns))
    op=LinearOperator((size,size),matvec=mv,dtype=float)
    E_=np.sort(eigsh(op,k=12,which="SA",ncv=64,tol=1e-10,return_eigenvectors=False));E_-=E_[0]
    f1,f2=E_[1],E_[2];b=E_[np.argmin(abs(E_-f1-f2))]
    return round(f1,4),round(f2,4),round(E_[3],4),round(E_[4],4),round((b-f1-f2)*1e6,2)

