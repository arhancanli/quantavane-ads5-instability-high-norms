# Independent check of the numbers behind Proposition 5.1 and of the exact statements of Section 2 (second program, no part shared with certificate.py).
# Multiple precision floating point for the stationary wave, exact fractions for the coefficients. Each section adds its checks to the list CH.
import os, sys, time, traceback, random; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); t0=time.time()
CH=[]
def check(name, ok): CH.append(bool(ok)); print(('OK     ' if ok else 'FAILED ')+name, flush=True)
def near(x, y, tol): return abs(float(x)-float(y))<=tol
from coefficients_b import *
from flint import arb, arb_mat, ctx
from math import sqrt
ctx.prec=260
def A_(x): return arb(x)
@lru_cache(None)
def ka(n): return (1/arb(N2(n))).sqrt()
GG={}
def G(n,j,k,l):
    q=key(n,j,k,l)
    if q not in GG: GG[q]=(arb(C(*q))/8*ka(n)*ka(j)*ka(k)*ka(l)/arb(w(n)*w(j)*w(k)*w(l)).sqrt()).mid()
    return GG[q]
VV={}
def v(j,k):
    q=(min(j,k),max(j,k))
    if q not in VV: VV[q]=(arb(v2(*q))*ka(j)*ka(k)/arb(w(j)*w(k)).sqrt()).mid()
    return VV[q]
def sec(name,f):
    try: f()
    except Exception: check('section '+name+' ran without an error',False); traceback.print_exc(limit=3)
    print('-- %s done %.0fs'%(name,time.time()-t0),flush=True)
def st(x,n=16): return arb(x).str(n,radius=False)
def cosc(Q,m):
    T0,T1=one,one-2*z
    for _ in range(m): T0,T1=T1,2*(one-2*z)*T1-T0
    p=Q*T0; s=q_(0); c=q_(1)
    for i in range(p.degree()+1): s+=p[i]*c; c*=q_(2*i+1,2*i+2)
    return s
def basics():
    print('G0000 exact',C(0,0,0,0)/q_(8*36)/N2(0)**2,' v00 exact',v2(0,0)/6/N2(0),' G0303',st(G(0,3,0,3)),' v03',st(v(0,3)))
    bad=0
    for (n,j,k,l) in ((1,4,2,3),(0,5,2,3),(7,1,3,5),(6,2,4,4),(9,0,4,5),(3,3,1,5),(4,2,0,6)):
        bad+=(C(n,j,k,l)!=C(k,l,n,j))+(C(n,j,k,l)!=C(j,n,k,l))+(C(n,j,k,l)!=C(n,j,l,k))
    print('value exact symmetry failures',bad,'of 21')
    print('value delay of ++ pairs (must be 0)',[str(cosc(QD((j,1),(k,1))[0],j+k+6)) for j,k in ((0,0),(1,0),(2,3),(5,5))])
    check('G_0000 = 88456/9009 and v_00 = 593/128, exact', C(0,0,0,0)/q_(8*36)/N2(0)**2==q_(88456,9009) and v2(0,0)/6/N2(0)==q_(593,128))
    check('symmetries of G, exact', bad==0)
    check('the delay of the four ++ pairs vanishes, exact', all(cosc(QD((j,1),(k,1))[0],j+k+6)==0 for j,k in ((0,0),(1,0),(2,3),(5,5))))
def lemma1():
    for (j,k) in ((0,0),(0,3),(3,3),(0,1),(2,4),(3,4)):
        r={}
        for n in (20,40,80,120):
            l=n+j-k; r[n]=float(G(n,j,k,l)-(w(n)+w(l))*v(j,k)/8)
        print('value Lemma 3.1 (j,k) = (%d,%d): v = %.10f, n (G - (om_n+om_l) v/8) for n = 20, 40, 80, 120:'%(j,k,float(v(j,k))),' '.join('%.4f'%(n*r[n]) for n in r))
        check('remainder of Lemma 3.1 of order 1/n, pair (%d,%d)'%(j,k), abs(120*r[120]-80*r[80])<0.1*abs(120*r[120]))
def univ():
    random.seed(5); worst=(0,)
    for _ in range(700):
        n=random.randrange(0,34); j=random.randrange(0,34); k=random.randrange(0,n+j+1); l=n+j-k
        if n==k and not n==j: continue
        x=abs(float(G(n,j,k,l)))/(1.5e-9*sqrt(w(n)*w(l))*(w(j)*w(k))**7.5); worst=max(worst,(x,n,j,k,l))
    print('value universal bound: largest value/bound on random quadruples',worst)
    check('universal bound (7.3) on 700 random quadruples', worst[0]<1)
def paper():
    I=int01
    def wk(k,l): W=ex(z*E(k)*E(l),2*y*y).integral(); return W-W(q_(0))
    X=lambda i,j,k,l: I(ex(d(i)*E(j)*E(k)*E(l)*z*z,y))
    Y=lambda i,j,k,l: I(4*z*z*z*d(i)*E(j)*d(k)*d(l))
    Wt=lambda i,j,k,l: I(E(i)*E(j)*wk(k,l))/2
    Wb=lambda i,j,k,l: I(2*z*y*d(i)*d(j)*wk(k,l))
    V=lambda i: I(E(i)*E(i))/2
    AA=lambda i: I(2*z*y*d(i)*d(i))
    G4=lambda i,j,k,l: I(ex(E(i)*E(j)*E(k)*E(l),2*y*y))
    K=lambda i,j,m: I(ex(E(i)*E(j)*E(m),2*y*y))
    def KKs(a,b,c,e,nu2):
        s=q_(0)
        for m in range(0,a+b+c+e+6):
            x=K(a,b,m)
            if x==0: continue
            u=K(c,e,m)
            if u==0: continue
            s+=x*u/N2(m)/q_(nu2-w(m)**2)
        return s
    f=0
    for l in (0,1,2,3):
        o=w(l); T=o**2*X(l,l,l,l)+3*Y(l,l,l,l)+4*o**4*Wt(l,l,l,l)+4*o**2*Wb(l,l,l,l)-84*G4(l,l,l,l)-800*(KKs(l,l,l,l,4*o*o)+2*KKs(l,l,l,l,0))
        f+=(T!=C(l,l,l,l)/4); 
        if l<2: print('  T_l without gauge term, l=%d: printed (3.40) %s  mine C/4 %s'%(l,T,C(l,l,l,l)/4))
    print('value T_l (3.40) of 2002.08393 against C/4: mismatches',f,'of 4')
    check('coefficients T_l as printed in 2002.08393, eq. (3.40), exact', f==0)
    f=0
    for (i,l) in ((0,1),(1,0),(0,3),(3,0),(2,5)):
        a,o=w(i),w(l); a2,o2=a*a,o*o
        R=q_(a2+o2,o2-a2)*(o2*X(i,l,l,i)-a2*X(l,i,i,l))+q_(4,o2-a2)*(o2*Y(i,l,i,l)-a2*Y(l,i,l,i))+q_(2*a2*o2,o2-a2)*(X(i,l,l,i)-X(l,i,l,i))+Y(i,i,l,l)+Y(l,l,i,i)+2*a2*o2*(Wt(i,i,l,l)+Wt(l,l,i,i))+2*a2*Wb(l,l,i,i)+2*o2*Wb(i,i,l,l)-168*G4(i,l,i,l)-1600*(KKs(i,l,i,l,(a-o)**2)+KKs(i,l,i,l,(a+o)**2))-1600*KKs(i,i,l,l,0)
        f+=(R!=C(l,i,i,l)/2)
        if R!=C(l,i,i,l)/2: print('  R mismatch',i,l,float(R*q_(10**6)),float(C(l,i,i,l)/2*q_(10**6)))
    print('value R_il (3.41) without gauge term against C/2: mismatches',f,'of 5')
    check('coefficients R_il as printed there, eq. (3.41), exact', f==0)
    f=0
    for (i,j,k) in ((1,2,0),(1,3,0),(2,2,1),(4,1,3),(5,2,3),(0,7,3),(3,4,1)):
        l=i+j-k; a,b,c,o=w(i),w(j),w(k),w(l); s1,s2,s3=q_(1,a+b),q_(1,a-c),q_(1,b-c)
        S=-(s1+s2+s3)*(a*b*c*X(l,i,j,k)-o*Y(i,l,j,k))/2-(s1-s2-s3)*(a*b*o*X(k,i,j,l)-c*Y(i,k,j,l))/2-(s1-s2+s3)*(a*c*o*X(j,i,k,l)-b*Y(i,j,k,l))/2-(s1+s2-s3)*(b*c*o*X(i,j,k,l)-a*Y(j,i,k,l))/2-84*G4(i,j,k,l)-800*(KKs(i,j,k,l,(a+b)**2)+KKs(i,k,j,l,(a-c)**2)+KKs(j,k,i,l,(b-c)**2))
        f+=(S!=C(l,k,i,j)/4)
        if S!=C(l,k,i,j)/4: print('  S mismatch',i,j,k,l,float(S*q_(10**6)),float(C(l,k,i,j)/4*q_(10**6)))
    print('value S_ijkl (3.42) against C/4: mismatches',f,'of 7')
    check('coefficients S_ijkl as printed there, eq. (3.42), exact', f==0)
NM=12; c0=[3*m for m in range(NM+1)]; c1=[3*m+1 for m in range(NM+1)]; c2=[3*m+2 for m in range(NM+1)]
def mats(A,rows,cols):
    M={}; P={}
    for n in rows:
        for l in cols:
            if (n-l)%3==0:
                s=arb(0)
                for j in c0:
                    k=n+j-l
                    if 0<=k<=c0[-1]: s+=G(n,j,k,l)*A[j]*A[k]
                M[n,l]=(4*s).mid()
            if (n+l)%3==0:
                s=arb(0)
                for k in c0:
                    m=n+l-k
                    if 0<=m<=c0[-1]: s+=G(n,l,k,m)*A[k]*A[m]
                P[n,l]=(2*s).mid()
    return M,P
def wave(r):
    A={n:arb(0) for n in c0}; A[0]=arb(1); A[3]=arb(r); lam=2*G(0,0,0,0); om=(4*G(3,0,0,3)-lam)/3
    for it in range(15):
        M,P=mats(A,c0,c0)
        Fv=[[sum((P[n,j]*A[j] for j in c0),arb(0))-(lam+n*om)*A[n]] for n in c0]       # 2 sum G AAA = P A
        J=[[-A[n],-n*A[n]]+[M[n,l]+P[n,l]-((lam+n*om) if n==l else 0) for l in c0[2:]] for n in c0]
        dx=arb_mat([[arb(x).mid() for x in row] for row in J]).solve(arb_mat([[arb(x[0]).mid()] for x in Fv]))
        lam=(lam-dx[0,0]).mid(); om=(om-dx[1,0]).mid()
        for a,n in enumerate(c0[2:]): A[n]=(A[n]-dx[2+a,0]).mid()
        if max(abs(float(dx[a,0])) for a in range(len(c0)))<1e-45: break
    return A,lam,om
def Wf(A,om,ph): return 2*sum((v(j,k)*A[j]*A[k]*(((k-j)*ph).cos()) for j in c0 for k in c0),arb(0))-om
def rho_(A,om,N=48):   # W has period 2pi/3
    s=arb(0)
    h=[2*arb.pi()*i/(3*N) for i in range(N)]
    # Fourier coefficients once
    co={}
    for j in c0:
        for k in c0: co[abs(k-j)]=co.get(abs(k-j),arb(0))+2*v(j,k)*A[j]*A[k]
    co[0]-=om; Ws=[sum((co[m]*(m*p).cos() for m in co),arb(0)) for p in h]
    return (N/sum((1/x for x in Ws),arb(0))).mid(),co
def Smatrix(A,lam,om):
    idx=c1+c2; M,P=mats(A,idx,idx); S={}
    for n in idx:
        for l in idx:
            S[n,l]=(M[n,l] if (n-l)%3==0 else P[n,l])-((lam+n*om) if n==l else 0)
    return S,idx
def lastpiv(S,chi,last):       # Schur complement of everything else on the listed modes, given S - chi J
    idx=[n for n in c1+c2 if n not in last]
    f=lambda n,l: arb(S[n,l]-(((chi if n%3==1 else -chi)) if n==l else 0)).mid()
    R=arb_mat([[f(n,l) for l in idx] for n in idx]); B=arb_mat([[f(n,l) for l in last] for n in idx]); X=R.solve(B)
    out=[[ (f(a,b)-sum((f(a,n)*X[i,q] for i,n in enumerate(idx)),arb(0))).mid() for q,b in enumerate(last)] for a in last]
    return out,X,idx
def piv(r):
    A,lam,om=wave(r); rh,co=rho_(A,om); S,idx=Smatrix(A,lam,om); p,X,ix=lastpiv(S,rh,[4]); return p[0][0],A,lam,om,rh,co,S,X,ix
def solve():
    a,b=arb('0.0812'),arb('0.0814'); pa,pb=piv(a)[0],piv(b)[0]
    for it in range(9):
        c=(b-pb*(b-a)/(pb-pa)).mid(); pc=piv(c)[0]; a,pa,b,pb=b,pb,c,pc
        if abs(float(pc))<1e-35: break
    p,A,lam,om,rh,co,S,X,ix=piv(b)
    print('value r0',st(b,22),'rho',st(rh,18),'lam',st(lam),'omega',st(om),'W0',st(co[0]),'pivot',st(p,3))
    check('r_* inside the certified interval, rho as certified', near(b,0.08130714454955,1e-7) and near(rh,-4.47982,4.7e-6) and near(co[0],-4.47991,4.7e-6))
    print('value A_6',st(A[6]),'A_9',st(A[9]),'A_36',st(A[36],3))
    for e in ('-1e-7','1e-7'): print('value last pivot (mode 4) at r0',e,st(piv(b+arb(e))[0],12))
    pm,pp=(piv(b+arb(e))[0] for e in ('-1e-7','1e-7')); check('(S5) sign change of the last pivot', float(pm)<0<float(pp) and near(pm,-1.8365e-6,1e-9) and near(pp,1.8365e-6,1e-9))
    u={n:-X[i,0] for i,n in enumerate(ix)}; u[4]=arb(1)
    print('value u_1',st(u[1]),'w_2',st(u[2]),'u_7',st(u[7]),'<x,Jx>',st(sum((u[n]**2*(1 if n%3==1 else -1) for n in u),arb(0))))
    check('eigenvector as certified', near(u[1],-0.14921,1e-5) and near(u[2],-0.21258,1e-5) and near(sum((u[n]**2*(1 if n%3==1 else -1) for n in u),arb(0)),0.98394,1e-5))
    res=max(abs(float(sum((S[n,l]*u[l] for l in u),arb(0))-rh*(1 if n%3==1 else -1)*u[n])) for n in u); print('  eigenvector residual %.1e'%res)
    # last two pivots of Q with modes 2, 1 last: elimination order ... 2, 1
    q,_,_=lastpiv(S,arb(0),[2,1]); p2=q[0][0]; p1=q[1][1]-q[0][1]*q[1][0]/q[0][0]
    idx=c1+c2
    import numpy as np
    Qn=np.array([[float(S[n,l]) for l in idx] for n in idx]); Jn=np.diag([1.0 if n%3==1 else -1.0 for n in idx])
    ev=np.linalg.eigvals(Jn@Qn); print('value pivots of Q (mode 2, mode 1 last)',st(p2),st(p1),'positive eigenvalues of Q:',int((np.linalg.eigvalsh(Qn)>0).sum()),'max imag of spectrum %.1e'%np.abs(ev.imag).max())
    print('value spectrum chi near 0:',' '.join('%.6f'%x for x in sorted(ev.real,key=abs)[:10]))
    ev_=sorted(ev.real,key=abs); check('(S4) two positive squares, real spectrum, eigenvalues -6.6187 and 18.2305', int((np.linalg.eigvalsh(Qn)>0).sum())==2 and np.abs(ev.imag).max()<1e-9 and min(abs(x+6.6187067) for x in ev_)<1e-3 and min(abs(x-18.230514) for x in ev_)<1e-3)
    check('(S6) distance of -2 rho from the spectrum', min(abs(x+2*float(rh)) for x in ev_)>0.5)
    q6,_,_=lastpiv(S,-2*rh,[5]); print('value S6 last pivot (mode 5) at -2 rho',st(q6[0][0]))
    check('(S6) last pivot as certified', near(q6[0][0],-0.5830,1.1e-4))
    S1=sum((v(n-1,n)*A[n-1]*u[n] for n in c1),arb(0))+sum((v(n,n+1)*A[n+1]*u[n] for n in c2 if n+1 in A),arb(0)); print('value 2S_1',st(2*S1))
    # c by quadrature: c = (1/2pi) int (rho/W)^2 2 S(phi) e^{i H(phi)} dphi, H' = rho/W; S real coefficients
    Sm={}
    for n in c1:
        for j in c0: Sm[n-j]=Sm.get(n-j,0.0)+float(v(j,n)*A[j]*u[n])      # e^{-i(k-j)phi}, j background, k=n
    for n in c2:
        for k in c0: Sm[k-n]=Sm.get(k-n,0.0)+float(v(n,k)*A[k]*u[n])
    N=960; ph=2*np.pi*np.arange(N)/N; Wn=sum(float(co[m])*np.cos(m*ph) for m in co); g=float(rh)/Wn
    gh=np.fft.fft(g)/N; H=ph.copy(); fr=np.fft.fftfreq(N,1.0/N)
    per=np.zeros(N,complex)
    for m in range(N):
        if 0<abs(fr[m])<N/2: per+=gh[m]/(1j*fr[m])*(np.exp(1j*fr[m]*ph)-1)
    H=ph+per.real
    Sp=sum(Sm[m]*np.exp(-1j*m*ph) for m in Sm); c=(g**2*2*Sp*np.exp(1j*H)).mean(); print('value coupling c (quadrature) %.12f %+.1ei'%(c.real,c.imag),'mean g %.12f'%g.mean(),'W min max %.6f %.6f'%(Wn.min(),Wn.max()))
    check('(S7) coupling c', near(2*S1,2.0952,1e-4) and near(c.real,2.0921459,1e-6) and abs(c.imag)<1e-12); check('(S2) W negative', Wn.max()<-4.45)
    # derivative with respect to r, det
    h=arb('1e-12'); A1,l1,o1=wave(b+h); A2,l2,o2=wave(b-h); lr=(l1-l2)/(2*h); wr=(o1-o2)/(2*h); print('value lam*om_r-om*lam_r',st(lam*wr-om*lr,12),'lam_r',st(lr,10),'om_r',st(wr,10))
    check('(S3c) determinant as certified', near(lam*wr-om*lr,143.757,1e-3))
    # class 0: L- on modes >= 6, L+ on dN=dE=0
    M,P=mats(A,c0,c0); D=lambda n,l:(lam+n*om) if n==l else arb(0)
    Lm=np.array([[float(M[n,l]-P[n,l]-D(n,l)) for l in c0] for n in c0]); Lp=np.array([[float(M[n,l]+P[n,l]-D(n,l)) for l in c0] for n in c0]); an=np.array([float(A[n]) for n in c0]); nn=np.array(c0,float)
    print('value L-A %.1e L-(nA) %.1e'%(np.abs(Lm@an).max(),np.abs(Lm@(nn*an)).max()),'spectrum L-',np.round(np.linalg.eigvalsh(Lm)[-4:],5),'L+',np.round(np.linalg.eigvalsh(Lp)[-4:],5))
    Zc=np.linalg.svd(np.vstack([an,nn*an]))[2][2:]; print('value largest eigenvalue of L+ on dN=dE=0: %.6f'%np.linalg.eigvalsh(Zc@Lp@Zc.T).max())
    check('(S3a) L- has two zero eigenvalues, the others are negative', np.abs(Lm@an).max()<1e-12 and np.abs(Lm@(nn*an)).max()<1e-12 and np.linalg.eigvalsh(Lm)[-3]<-14)
    check('(S3b) L+ negative on the constraint space', np.linalg.eigvalsh(Zc@Lp@Zc.T).max()<-14)
def vanishing():      # Proposition 2.1: all frequencies of the same sign, n = p+r+u+6; each splitting separately, and the closed forms (2.17)
    def split(n,p,r,u):
        t=(n,-1); Q,D=QD((p,1),(r,1))
        return int01(ex(z*Q*KK(t,(u,1))+8*D*E(n)*E(u),2*y*y)), int01(ex(E(n)*E(u)*g((p,1),(r,1)),2*y*y))
    def lead(p,r,u):
        P,R,U=p+3,r+3,u+3; s=P+R; N=s+U; Q,D=QD((p,1),(r,1)); m=lambda f:f[f.degree()]
        X=4*U*(N+U)*Q*E(u)-4*z*y*Q.derivative()*d(u)-8*ex((Q-D)*E(u),z); k=1/(m(E(p))*m(E(r))*m(E(u)))
        al=q_(-32*P*R*U*(2*N+1),s*(s+1)); be=q_(32*P*R,s)*(U*N+2+U+q_((N+1)*(U*U+U-2),s+1))
        return X[N+1]*k==al and X[N]*k==be and X.degree()==N+1
    bad=bl=c=0
    for p in range(7):
        for r in range(p,7):
            for u in range(7):
                n=p+r+u+6; a,b=split(n,p,r,u); c+=1
                bad+=(a!=0)+(b!=0)+(int01(ex(E(n)*E(p)*E(r)*E(u),2*y*y))!=0); bl+=not lead(p,r,u)
    print('value cases',c,'nonzero parts',bad,'closed forms wrong',bl)
    check('coefficients of type +++ vanish in %d cases, each part separately, exact'%c, bad==0 and bl==0)
    check('control: n = p+r+u+5 is not resonant and gives a nonzero number', split(5,0,0,0)[0]!=0)
if __name__=='__main__':
    sec('basics',basics); sec('solve',solve); sec('paper',paper); sec('lemma1',lemma1); sec('univ',univ); sec('vanishing',vanishing)
    ok=all(CH) and len(CH)==26; print('value number of checks',len(CH)); print('RESULT ALL CHECKS PASSED' if ok else 'RESULT NOT ALL CHECKS PASSED'); sys.exit(0 if ok else 1)
