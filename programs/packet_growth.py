# Illustration in floating point (not used in the proof): short wave packets on the stationary wave with its ripple, in the RESONANT system with the modes 0..127.
# Norm: X_4 = 2^(1/2) times the norm of h^(9/2). The wave c starts from A + eps b (no second order term). The packets, with mode numbers M = 18 and 40, are placed on the locked
# rays and follow the linearised system along c. Compared are the growth of the wave itself, of the packets, of a packet of vanishing wave length (from the light rays
# of c), and the prediction of Lemma 5.5 at the time L/eps. Control: the same wave without the ripple (eps = 0), up to the slow time 16.
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_check import *
import numpy as np
from numpy.polynomial import legendre as leg
b_=arb('0.08130714454638621402555'); p,A_,lam,omg,rh,co,S,X,ix=piv(b_); u_={n:-X[i,0] for i,n in enumerate(ix)}; u_[4]=arb(1)
N=128; K=24; SG=4.0; WID=.2; c_=2.0921459337; lam=float(lam); omg=float(omg); A=np.zeros(N); b=np.zeros(N)
for n in c0:
    if n<=K: A[n]=float(A_[n])
for n in u_:
    if n<=K: b[n]=float(u_[n])
# ---------- basis e_n and de_n/dx at Gauss points in z = sin^2 x, matrix IT: f@IT = integral of f from 0 to z
nm=N+K+4; Q=N+K+12; x,wt=leg.leggauss(Q); z=(x+1)/2; wt=wt/2; y=-x; om=2*np.arange(nm)+6.0
e=np.zeros((nm,Q)); d=np.zeros((nm,Q)); an=lambda n:-5.0/((2*n+5)*(2*n+7)); bn=lambda n:np.sqrt((n+1.0)*(n+6))/(2*n+7)
e[0]=np.sqrt(120.)*z*(1-z)**2; d[0]=np.sqrt(120.)*(1-z)*(1-3*z)
for n in range(nm-1):
    e[n+1]=((y-an(n))*e[n]-(bn(n-1)*e[n-1] if n else 0))/bn(n); d[n+1]=((y-an(n))*d[n]-2*e[n]-(bn(n-1)*d[n-1] if n else 0))/bn(n)
mw=wt*z/(2*(1-z)**2); D=2*np.sqrt(z*(1-z))*d
V=leg.legvander(x,Q-1); Vi=((2*np.arange(Q)+1)/2)[:,None]*V.T*(2*wt)
IT=(np.array([leg.legval(x,leg.legint(np.eye(Q)[k],lbnd=-1))/2 for k in range(Q)]).T@Vi).T
# ---------- coefficients G_njkl, j,k <= K, l = n+j-k, from (2.12), (2.13); v_jk from (3.1)
def pairs(I,J,sg):       # Q, D, R, e e for the pairs (I,J): one bar if sg = -1, none if sg = 1
    ee=e[I]*e[J]; Kk=D[I]*D[J]-sg*(om[I]*om[J])[:,None]*ee; Dd=(Kk@wt)[:,None]-Kk@IT; Ww=((Kk+8*ee/z)*z/(2*(1-z)**2))@IT
    nu=(om[J]+sg*om[I])[:,None]; gm=(ee/z*mw)@e.T; q=om[None,:]**2-nu**2; r=np.where(abs(q)>1,gm/np.where(abs(q)>1,q,1),0.)
    return 2*(1-z)**2/z*Ww+Dd, Dd, r@e, ee
C1=np.zeros((N,K+1,N)); C3=np.zeros((N,K+1,K+1)); vjk=np.zeros((K+1,K+1))
P=3*N; xg=(np.arange(P)+.5)*np.pi/(2*P); Lg=leg.legvander(-np.cos(2*xg),Q-1)@Vi
for s in range(-K,N):            # splitting (j bar, k | l), k = j+s, n = l+s
    J=np.arange(max(0,-s),min(K+1,N-s)); k=J+s; Qq,Dd,R,ee=pairs(J,k,-1); u=k<=K
    vjk[J[u],k[u]]=(Qq[u]@Lg.T@np.cos(2*s*xg))/P/np.sqrt(om[J[u]]*om[k[u]])
    n=np.arange(max(0,s),min(N,N+s)); l=n-s; en=e[n]*e[l]; Y=Qq@((D[n]*D[l]+(om[n]*om[l])[:,None]*en)*mw).T+(8*Dd+3200*R)@(en/z*mw).T
    for i in range(len(J)): C1[n,J[i],k[i]]=Y[i]
for s in range(N+K):             # splitting (k, l | j bar), k+l = n+j = s, with the quartic term
    k=np.arange(max(0,s-N+1),min(K+1,s+1)); l=s-k; Qq,Dd,R,ee=pairs(k,l,1); j=k; n=l
    en=e[n]*e[j]; Y=Qq@((D[n]*D[j]-(om[n]*om[j])[:,None]*en)*mw).T+(8*Dd+3200*R-336*ee)@(en/z*mw).T
    for i in range(len(k)): C3[n,j,k[i]]=Y[i]
Gn=np.zeros((N,K+1,K+1)); qn,qj,qk=(t.ravel() for t in np.meshgrid(np.arange(N),np.arange(K+1),np.arange(K+1),indexing='ij')); ql=qn+qj-qk; ok=(ql>=0)&(ql<N); qn,qj,qk,ql=(t[ok] for t in (qn,qj,qk,ql))
Gn[qn,qj,qk]=(C1[qn,qj,qk]+C1[qn,qj,ql]+C3[qn,qj,qk])/8/np.sqrt(om[qn]*om[qj]*om[qk]*om[ql]); del C1,C3
SS=2*K+1; GT=np.zeros((N,SS,K+1)); VT=np.zeros((SS,K+1))
for s in range(-K,K+1): j=np.arange(max(0,-s),min(K+1,K+1-s)); GT[:,s+K,j]=4*Gn[:,j,j+s]; VT[s+K,j]=vjk[j,j+s]
ns=np.arange(N)[:,None]-np.arange(-K,K+1)[None,:]; ns=np.where((ns<0)|(ns>=N),N,ns); kk=np.arange(K+1); GP=np.zeros((SS,SS,K+1))
for n in range(SS):
    for j in range(SS-n): g=Gn[n,j] if j<=K else Gn[j,n]; l=n+j-kk; GP[n,j]=np.where((l>=0)&(l<=K),2*g,0)
lj=(np.arange(SS)[:,None]+np.arange(SS)[None,:])[:,:,None]-kk; lj=np.where((lj>=0)&(lj<=K),lj,0)
kx=kk[None,:]+np.arange(-K,K+1)[:,None]; kb=(kx<0)|(kx>K); kx=np.where(kb,0,kx); fr=lam+np.arange(N)*omg
def mats(c): u=np.where(kb,0,c[kk].conj()[None,:]*c[kx]); return np.einsum('nsj,sj->ns',GT,u.real)+1j*np.einsum('nsj,sj->ns',GT,u.imag), (VT*u).sum(1)
def ap(T,v): return (T*np.append(v,0)[ns]).sum(1)
half=np.where(np.arange(N)<=K,.5,1.0); h=mats(A.astype(complex))[0][:,K].real-fr; h[[0,3,6]]=0        # h: diagonal part, integrated exactly
def rhs(U,ph):      # U = [wave, packets]; co-moving frame; rays phi and the derivative of their speed
    c=U[0]; T,Vh=mats(c); w=c[kk]*c[lj]; Pm=(GP*w.real).sum(2)+1j*(GP*w.imag).sum(2); o=np.empty_like(U); r=fr+h; o[0]=1j*(ap(T,c*half)-r*c)
    for i in range(1,len(U)): v_=ap(T,U[i]); v_[:SS]+=Pm@U[i][:SS].conj(); o[i]=1j*(v_-r*U[i])
    q=np.arange(1,K+1); E_=np.exp(-1j*np.outer(ph,q)); Vm=Vh[K+1:]; return o, 2*(Vh[K].real+2*(E_@Vm).real)-omg, 4*(E_@(-1j*q*Vm)).real
w9=(om[:N]/6)**(2*SG+1); nrm=lambda a:np.sqrt((w9*abs(a)**2).sum())
def packet(M): o=om[:N]-om[M]; return np.exp(-o**2*WID**2/2)*np.exp(1j*o*np.pi/4)
gam=np.linspace(-.6,.6,81); gw=np.exp(-gam**2/WID**2)
print('G_0000 - 88456/9009 = %.1e, v_00 - 593/128 = %.1e, residual of the stationary wave %.1e  %.0fs'%(Gn[0,0,0]-88456/9009,vjk[0,0]-593/128,abs(rhs(np.array([A],complex),np.zeros(1))[0][0]+1j*h*A).max(),time.time()-t0),flush=True)
check('coefficients and stationary wave',abs(Gn[0,0,0]-88456/9009)<1e-9 and abs(vjk[0,0]-593/128)<1e-9 and abs(rhs(np.array([A],complex),np.zeros(1))[0][0]+1j*h*A).max()<1e-9)
print('  eps    L | growth of the norm of X_4, end/start: wave alone | packet M = 18, M = 40 | vanishing wave length (rays) | predicted | error of N')
res={}
for eps in (.01,.005,0.):
    T=.16/eps if eps else 16.; U=np.array([A+eps*b,packet(18),packet(40)],complex); ph=np.pi/2+2*gam; lg=0*ph; st=int(round(T/2/.01)); dt=T/2/st; e1=np.exp(.5j*h*dt); e2=e1*e1; n0=[nrm(t) for t in U]; q0=(abs(U[0])**2).sum(); top=0
    for o in (1,2):
        for _ in range(st):
            k1,f1,g1=rhs(U,ph); k2,f2,g2=rhs(e1*(U+dt/2*k1),ph+dt/2*f1); k3,f3,g3=rhs(e1*U+dt/2*k2,ph+dt/2*f2); k4,f4,g4=rhs(e2*U+dt*e1*k3,ph+dt*f3)
            U=e2*U+dt/6*(e2*k1+2*e1*(k2+k3)+k4); ph=ph+dt/6*(f1+2*f2+2*f3+f4); lg=lg+dt/6*(g1+2*g2+2*g3+g4)
        q=2*c_*eps*T*o/2; ra=np.sqrt((gw*np.exp(-(2*SG+1)*lg)).sum()/gw.sum()); pr=np.sqrt((gw*(np.cosh(q)+np.cos(2*gam)*np.sinh(q))**(2*SG+1)).sum()/gw.sum()); g=[nrm(t)/m for t,m in zip(U,n0)]; er=abs((abs(U[0])**2).sum()/q0-1)
        print('%.4f %.2f | %.3f | %.2f %.2f | %.2f | %.2f | %.1e   %.0fs'%(eps,eps*T*o/2,*g,ra,pr,er,time.time()-t0),flush=True); res[eps,o]=(*g,ra,pr,er)
check('N is conserved',max(r[5] for r in res.values())<1e-6)
check('the wave alone changes its norm by less than 5 percent',all(abs(r[0]-1)<.05 for r in res.values()))
check('eps = 0.005: the packet with M = 40 and the rays agree with the prediction within 15 percent',all(abs(res[.005,o][i]/res[.005,o][4]-1)<.15 for o in (1,2) for i in (2,3)))
check('control without the ripple: the packets grow by less than 15 percent',all(abs(res[0.,o][i]-1)<.15 for o in (1,2) for i in (1,2,3)))
print('time %.0fs'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(CH) and len(CH)==5 else 'RESULT NOT ALL CHECKS PASSED'); sys.exit(0 if all(CH) else 1)
