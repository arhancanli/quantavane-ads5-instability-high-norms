# Exact interaction coefficients of the resonant system (paper, Section 2), first program. Variable z = sin^2 x, exact rational polynomials.
from flint import fmpq, fmpq_poly
from functools import lru_cache
from math import comb
Z=fmpq_poly([0,1]); O=fmpq_poly([1]); Y=O-Z
def om(n): return 6+2*n
@lru_cache(None)
def P(n):  # Jacobi P_n^{(3,2)}(1-2z) up to normalisation: 2F1(-n,n+6;4;z)
    c=[fmpq(1)]
    for k in range(n): c.append(c[-1]*fmpq((k-n)*(n+6+k),(4+k)*(k+1)))
    return fmpq_poly(c)
@lru_cache(None)
def E(n): return Z*Y*Y*P(n)
@lru_cache(None)
def dE(n): return E(n).derivative()
def I(p):
    q=p.integral(); return q(fmpq(1))-q(fmpq(0))
def exq(a,b):
    q,r=divmod(a,b); assert r==0; return q
@lru_cache(None)
def hn(n): return I(exq(Z*E(n)*E(n),2*Y*Y))      # norm^2
# signed mode u=(n,s): field E_n exp(-i s omega_n t)
@lru_cache(None)
def KK(u,v):
    (n,s),(k,t)=u,v
    return 4*Z*Y*dE(n)*dE(k)-s*t*om(n)*om(k)*E(n)*E(k)
@lru_cache(None)
def W(u,v):
    (n,s),(k,t)=u,v; nu=s*om(n)+t*om(k)
    if nu!=0:
        return exq(2*Z*Z*(t*om(k)*dE(n)*E(k)+s*om(n)*E(n)*dE(k)),Y)*fmpq(1,nu)
    r=exq(Z*KK(u,v)+8*E(n)*E(k),2*Y*Y); q=r.integral(); return q-q(fmpq(0))
@lru_cache(None)
def J(a,b):   # coefficients g_m of E_a E_b/z = sum g_m E_m (list), m<=a+b+2
    f=exq(E(a)*E(b),2*Y*Y); return [I(f*E(m)) for m in range(a+b+3)]
def nu(u,v): return u[1]*om(u[0])+v[1]*om(v[0])
def Xg(u,v,p,q): return -I(KK(u,v)*W(p,q))/2
def XJ(u,v,p,q):
    f=nu(u,v); A=J(*sorted((u[0],v[0]))); B=J(*sorted((p[0],q[0]))); s=fmpq(0)
    for m in range(min(len(A),len(B))):
        if A[m]!=0 and B[m]!=0: s+=A[m]*B[m]/hn(m)/(om(m)**2-f*f)
    return -800*s
def K4(u1,u2,u3,u4):
    a=[u1,u2,u3,u4]; s=168*I(exq(E(u1[0])*E(u2[0])*E(u3[0])*E(u4[0]),2*Y*Y))
    for (i,j,k,l) in ((0,1,2,3),(2,3,0,1),(0,2,1,3),(1,3,0,2),(0,3,1,2),(1,2,0,3)):
        s+=Xg(a[i],a[j],a[k],a[l])+XJ(a[i],a[j],a[k],a[l])
    return s
@lru_cache(None)
def K(n,j,k,l): return K4((n,-1),(j,-1),(k,1),(l,1))   # H_res = sum_{n+j=k+l} K conj(z_n z_j) z_k z_l
def T(n,j):  # coefficient of |a_n|^2|a_j|^2 in H_res (n!=j), of |a_n|^4 for n=j
    c=4 if n!=j else 1
    return c*K(n,j,n,j)/(4*om(n)*om(j)*hn(n)*hn(j))
# light ray: delay velocity of the pair (n,k): V = sum_{n,k} Vp(n,k) conj(z_n) z_k e^{..}, V=(1/pi) int_period (A2+delta2) along x=|t|
def avgcos(p,m): # average over t of p(sin^2 t) cos(2 m t)
    m=abs(m); T0,T1=O,O-2*Z
    for _ in range(m): T0,T1=T1,2*(O-2*Z)*T1-T0
    q=p*T0; return sum((q[i]*fmpq(comb(2*i,i),4**i) for i in range(q.degree()+1)),fmpq(0))
@lru_cache(None)
def Vp(n,k):  # full symmetric pair (both orders summed => factor 2)
    u,v=(n,-1),(k,1)
    w=KK(u,v); q=w.integral(); d=O*q(fmpq(1))-q
    Q=exq(2*Y*Y*W(u,v),Z)+d
    return 2*avgcos(Q,k-n)
def Va(n): return Vp(n,n)/(2*om(n)*hn(n))   # per |a_n|^2 = 1
