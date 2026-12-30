# Numerical test of the approximation theorem (Theorem 2 of the paper; floating point, not used in the proof).
# The field equations (2.1), (2.2) are integrated in the basis e_n without averaging, from the data eps*U_1(0), up to the time T/eps^2, for eps, eps/2, eps/4.
# D(eps) = largest distance in X_2 between this solution and eps*U_1(t, eps^2 t) at 20 times. Theorem 2 says D = O(eps^2): each halving divides D by about 4.
# Control: the same comparison with all resonant coefficients G divided by 2. Then D is of order eps, and each halving divides it only by about 2.
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from numpy.polynomial import legendre as leg
from coefficients_b import C, N2, w, key
t0=time.time()
def frac(x): return int(x.p)/int(x.q)
# ---------- resonant system, modes 0..NT, exact coefficients rounded to double precision
NT=14; h=[frac(N2(n)) for n in range(NT+1)]; GG={}
def G(n,j,k,l):
    q=key(n,j,k,l)
    if q not in GG: GG[q]=frac(C(*q))/8/np.sqrt(h[n]*h[j]*h[k]*h[l]*w(n)*w(j)*w(k)*w(l))
    return GG[q]
Q4=[(n,j,k,n+j-k,G(n,j,k,n+j-k)) for n in range(NT+1) for j in range(NT+1) for k in range(max(0,n+j-NT),min(NT,n+j)+1)]
n_,j_,k_,l_=(np.array([x[i] for x in Q4]) for i in range(4)); g_=np.array([x[4] for x in Q4])
def res(a,f):
    t=g_*a[j_].conj()*a[k_]*a[l_]; return 2j*f*(np.bincount(n_,t.real,NT+1)+1j*np.bincount(n_,t.imag,NT+1))
def resonant(a,T,J,f):          # values at the slow times T*i/J, i = 1..J
    out=[]; M=200; dt=T/J/M
    for _ in range(J):
        for _ in range(M):
            k1=res(a,f); k2=res(a+dt/2*k1,f); k3=res(a+dt/2*k2,f); k4=res(a+dt*k3,f); a=a+dt/6*(k1+2*k2+2*k3+k4)
        out.append(a)
    return out
# ---------- field equations (2.1), (2.2), delta = 0 at the boundary, modes 0..N-1, Gauss points in z = sin^2 x
class Full:
    def __init__(s,N):
        s.N=N; Q=3*N+6; x,wt=leg.leggauss(Q); z=(x+1)/2; wt=wt/2; y=1-2*z; s.z=z; s.om=2*np.arange(N)+6.0
        e=np.zeros((N,Q)); d=np.zeros((N,Q))        # e_n and de_n/dz by the recurrence (3.4)
        an=lambda n:-5.0/((2*n+5)*(2*n+7)); bn=lambda n:np.sqrt((n+1.0)*(n+6))/(2*n+7)       # y e_n = b_n e_(n+1) + a_n e_n + b_(n-1) e_(n-1)
        e[0]=np.sqrt(120.)*z*(1-z)**2; d[0]=np.sqrt(120.)*(1-z)*(1-3*z)
        for n in range(N-1):
            e[n+1]=((y-an(n))*e[n]-(bn(n-1)*e[n-1] if n else 0))/bn(n); d[n+1]=((y-an(n))*d[n]-2*e[n]-(bn(n-1)*d[n-1] if n else 0))/bn(n)
        mw=wt*z/(2*(1-z)**2); dx=2*np.sqrt(z*(1-z))*d                # mu dx = z dz/(2(1-z)^2)
        s.E=e; s.D=dx; s.Em=e*mw; s.Dm=dx*mw; s.w=wt; s.m1=z/(1-z)**2
        s.defect=max(abs(s.Em@e.T-np.eye(N)).max(), abs(s.Dm@dx.T+8*(s.Em/z)@e.T-np.diag(s.om**2)).max()/s.om[-1]**2)
        V=leg.legvander(x,Q-1); Vi=((2*np.arange(Q)+1)/2)[:,None]*V.T*(2*wt)
        s.I=np.array([leg.legval(x,leg.legint(np.eye(Q)[k],lbnd=-1))/2 for k in range(Q)]).T@Vi          # integral from 0 to z
        s.cF=np.sqrt(2/s.om); s.cG=np.sqrt(2*s.om)
    def nl(s,a):
        c=s.cF*a.real; g=s.cG*a.imag; B=c@s.E; Bx=c@s.D; P=g@s.E; z=s.z; e2=np.exp(-2*B); e8=e2**4
        K=Bx*Bx+P*P; U=(3+e8-4*e2)/(3*z); i1=s.I@K; dl=s.w@K-i1; ed=np.exp(-dl)
        al1=np.expm1(-dl)-(s.I@(s.m1*(K+U)*ed))/s.m1                  # al - 1, al = A exp(-delta)
        f=s.Em@(al1*P); h=-(s.Dm@(al1*Bx))-s.Em@((4/3*ed*(e2-e8)-8*B)/z)
        return (s.om*f+1j*h)/s.cG
    def run(s,a,t,st,J):         # Runge-Kutta 4 in the interaction picture, J*st steps up to the time t, values at J times
        dt=t/J/st; e1=np.exp(-.5j*s.om*dt); e2=e1*e1; out=[]
        for _ in range(J):
            for _ in range(st):
                k1=s.nl(a); k2=s.nl(e1*(a+dt/2*k1)); k3=s.nl(e1*a+dt/2*k2); k4=s.nl(e2*a+dt*e1*k3); a=e2*a+dt/6*(e2*k1+2*e1*(k2+k3)+k4)
            out.append(a)
        return out
CH=[]
def check(name,ok): CH.append(bool(ok)); print(('OK     ' if ok else 'FAILED ')+name,flush=True)
E0=.02; J=20; T=40*np.pi*E0**2; start=np.zeros(NT+1,complex); start[0]=1; start[1]=.3; start[3]=.1j
F=Full(22); print('basis: defect %.1e'%F.defect); check('basis orthonormal, stiffness matrix diagonal',F.defect<1e-10)
R=resonant(start,T,J,1.0); W=resonant(start,T,J,.5)
print('resonant system: T = %.4f, |a_n(T)| for n = 0..5:'%T,' '.join('%.4f'%abs(x) for x in R[-1][:6]),', |a_14(T)| = %.1e'%abs(R[-1][NT]),' %.0fs'%(time.time()-t0),flush=True)
def dist(full,ref,eps,Fu):       # norm of X_2 = 2^(1/2) times the norm with weight om^(5/2)
    r=[]
    for i,a in enumerate(full):
        b=np.zeros(Fu.N,complex); b[:NT+1]=eps*ref[i]*np.exp(-1j*Fu.om[:NT+1]*T*(i+1)/J/eps**2); r.append(np.sqrt(2*(Fu.om**5*abs(a-b)**2).sum()))
    return max(r)
def full(Fu,eps,st):
    a=np.zeros(Fu.N,complex); a[:NT+1]=eps*start; return Fu.run(a,T/eps**2,st,J)
D=[]; W_=[]; size=np.sqrt(2*(F.om[:NT+1]**5*abs(start)**2).sum())
for m in range(3):
    eps=E0/2**m; X=full(F,eps,600*4**m); D.append(dist(X,R,eps,F)); W_.append(dist(X,W,eps,F))
    if m==0: X0=X
    print('eps %.4f, time T/eps^2 = %7.1f: D/(eps |U_1(0)|) = %.3e, D/eps^2 = %.4e | control (G/2): D/(eps |U_1(0)|) = %.3e  %.0fs'%(eps,T/eps**2,D[-1]/eps/size,D[-1]/eps**2,W_[-1]/eps/size,time.time()-t0),flush=True)
F2=Full(28); X2=full(F2,E0,1200); e=max(np.sqrt(2*(F.om**5*abs(a-b[:22])**2).sum()) for a,b in zip(X0,X2))
print('discretisation: 28 modes and half the time step change the solution by %.1e (D = %.1e)'%(e,D[0])); check('discretisation error below 1 percent of D',e<.01*D[0])
r=[D[0]/D[1],D[1]/D[2]]; q=[W_[0]/W_[1],W_[1]/W_[2]]
print('factors D(eps)/D(eps/2): %.3f %.3f, control: %.3f %.3f'%(*r,*q))
check('approximation of second order: factors between 3.4 and 4.8, the last one within 10 percent of 4',all(3.4<x<4.8 for x in r) and abs(r[1]-4)<.4)
check('control: with wrong coefficients the factors are below 2.6',all(x<2.6 for x in q))
print('time %.0fs'%(time.time()-t0)); print('RESULT ALL CHECKS PASSED' if all(CH) and len(CH)==4 else 'RESULT NOT ALL CHECKS PASSED'); sys.exit(0 if all(CH) else 1)
