# Illustration of Lemmas 5.4 and 5.5 in floating point (not used in the proof): the truncated resonant system with modes 0..24 is integrated from A + eps b
# (without the second order term), together with 36 light rays and the logarithm of their derivative X_theta. Predicted: log min X_theta = -2|c|L at the time L/eps.
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_check import *
import numpy as np
b_=arb('0.08130714454638621402555'); p,A,lam,om,rh,co,S,X,ix=piv(b_); u={n:-X[i,0] for i,n in enumerate(ix)}; u[4]=arb(1)
NT=24; A0=np.zeros(NT+1); b0=np.zeros(NT+1); lam=float(lam); om=float(om); chi=float(rh)
for n in c0:
    if n<=NT: A0[n]=float(A[n])
for n in u:
    if n<=NT: b0[n]=float(u[n])
sg=np.array([0 if n%3==0 else (1 if n%3==1 else -1) for n in range(NT+1)])
q=[(n,j,k,n+j-k,(1 if 2*k==n+j else 2)*float(G(n,j,k,n+j-k))) for n in range(NT+1) for j in range(NT+1) for k in range(max(0,n+j-NT),(n+j)//2+1)]
n_,j_,k_,l_=(np.array([x[i] for x in q]) for i in range(4)); g_=2*np.array([x[4] for x in q]); print('quadruples',len(q),'%.0fs'%(time.time()-t0),flush=True)
fr=lam+om*np.arange(NT+1)
vm=np.array([[float(v(j,k)) for k in range(NT+1)] for j in range(NT+1)]); ms=np.arange(1,NT+1)
def rhs(c,ph):      # co-moving frame; W and its derivative along the rays phi
    t=g_*c[j_].conj()*c[k_]*c[l_]; f=np.bincount(n_,t.real,NT+1)+1j*np.bincount(n_,t.imag,NT+1)
    B=vm*np.outer(c.conj(),c); V0=np.trace(B).real; Vm=np.array([np.trace(B,m) for m in ms])
    e=np.exp(-1j*np.outer(ph,ms)); W=2*(V0+2*(e@Vm).real)-om; Wp=2*2*(e@(-1j*ms*Vm)).real
    return 1j*(f-fr*c),W,Wp
c_=2.0921459337; rel=[]; devs=[]; errs=[]
for eps,Lm in ((0.01,2.0),(0.005,2.0),(0.0025,2.0)):
    c=(A0+eps*b0).astype(complex); ph=2*np.pi*np.arange(36)/36; lg=np.zeros(36); dt=0.008; T=Lm/eps; K=int(round(T/dt)); nxt=1; dev=0
    for s in range(K):
        k1=rhs(c,ph); k2=rhs(c+dt/2*k1[0],ph+dt/2*k1[1]); k3=rhs(c+dt/2*k2[0],ph+dt/2*k2[1]); k4=rhs(c+dt*k3[0],ph+dt*k3[1])
        c=c+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); ph=ph+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); lg=lg+dt/6*(k1[2]+2*k2[2]+2*k3[2]+k4[2])
        t=(s+1)*dt
        if s%200==0: dev=max(dev,np.abs(np.abs(c)-np.abs(A0+eps*b0*np.exp(1j*chi*t*sg))).max())
        if t*eps>=nxt-1e-9:
            err=abs((abs(c)**2).sum()-(abs(A0+eps*b0)**2).sum()); nxt+=1
            print('eps %.4f, L = %.0f: log min X_theta %.3f, predicted %.3f, deviation of the moduli / eps^2 %.1f, error of N %.1e'%(eps,t*eps,lg.min(),-2*c_*t*eps,dev/eps**2,err),flush=True)
    rel.append(abs(lg.min()/(-2*c_*Lm)-1)); devs.append(dev/eps**2); errs.append(err)
check('relative error of the predicted blueshift decreases with eps and is below 1 percent at eps = 0.0025', rel[0]>rel[1]>rel[2] and rel[2]<0.01)
check('the deviation of the moduli stays of order eps^2 up to t = 800', max(devs)<45)
check('N is conserved', max(errs)<1e-6)
print('time %.0fs'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(CH) and len(CH)==3 else 'RESULT NOT ALL CHECKS PASSED'); sys.exit(0 if all(CH) else 1)
