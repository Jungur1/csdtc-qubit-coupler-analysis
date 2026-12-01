"""Reproduce Li et al. 2025 (arXiv:2503.03053) zero-flux modes and ZZ from Table SI."""
import numpy as np, scipy.linalg as sl
e, h = 1.602176634e-19, 6.62607015e-34
def solve(Ic5, flux=0.0, C34=30.3, keep=7, N=20, cap=None):
    """cap: optional dict C11..C34 in fF (Table SI convention), e.g. from csdtc_q3d_model."""
    t = dict(C11=108, C22=80, C33=90, C44=90, C12=.002, C13=12.6, C14=.06, C23=.06, C24=12.6, C34=C34)
    t.update(cap or {})
    C = np.diag([float(t[f"C{i}{i}"]) for i in range(1,5)])
    for i, j, c in [(i,j,t[f"C{i+1}{j+1}"]) for i in range(4) for j in range(i+1,4)]:
        C[i,i]+=c; C[j,j]+=c; C[i,j]-=c; C[j,i]-=c
    K = 4*e**2/2/h/1e9*1e15*np.linalg.inv(C)
    n = np.diag(np.arange(-N,N+1.)); up = np.eye(2*N+1,k=-1)
    EJ = lambda Ic: Ic*1e-9/(4*np.pi*e)/1e9
    loc=[]
    for i,Ic in enumerate((26.7,26.6,55.2,55.2)):
        w,v=sl.eigh(K[i,i]*n@n-EJ(Ic)/2*(up+up.T),subset_by_index=[0,keep-1])
        loc.append((w,v.T@n@v,v.T@up@v))
    def op(d):
        M=np.ones((1,1))
        for i in range(4): M=np.kron(M,d.get(i,np.eye(keep)))
        return M
    H=sum(op({i:np.diag(loc[i][0])}) for i in range(4))
    for i in range(4):
        for j in range(i+1,4): H=H+2*K[i,j]*op({i:loc[i][1],j:loc[j][1]})
    X=op({3:loc[3][2],2:loc[2][2].T})*np.exp(-2j*np.pi*flux)
    H=H-EJ(Ic5)/2*(X+X.conj().T)
    if flux==0: H=H.real
    E=sl.eigh(H,eigvals_only=True,subset_by_index=[0,15]); E-=E[0]
    f1,f2=E[1],E[2]
    e11=E[np.argmin(abs(E-f1-f2))]
    return f1,f2,E[3],E[4],(e11-f1-f2)*1e6

if __name__ == "__main__":
    print("paper: 3.945 4.443 M=5.987 P=6.358 ZZ=-35.4 kHz")
    for Ic5 in (11.9,1.9):
        for k in (6,7):
            r=solve(Ic5,keep=k); print(Ic5,k,["%.3f"%x for x in r],flush=True)
        L=h/(4*np.pi*e*Ic5*1e-9); print(" LJ5 nH=%.2f LC GHz=%.3f"%(L*1e9,1/(2*np.pi*np.sqrt(L*30.3e-15))/1e9),
          "C34(formula) fF=%.1f"%(1e15/(L*(2*np.pi)**2*3.945e9*4.443e9)),flush=True)
    for c in (0,20,40,50,60): print("C34",c,"ZZ kHz %.1f"%solve(11.9,C34=c,keep=6)[4],flush=True)

