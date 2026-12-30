# Exact interaction coefficients, second program, written from the field equations (paper, equations (2.7) to (2.13)) without the first one. Exact rational polynomials in z = sin^2 x.
from flint import fmpq as q_, fmpq_poly as pol
from functools import lru_cache
z=pol([0,1]); one=pol([1]); y=one-z
def w(n): return 2*n+6
@lru_cache(None)
def E(n):                      # z(1-z)^2 F, F regular solution of z(1-z)F''+(4-7z)F'+n(n+6)F=0, F(0)=1
    f=[q_(1)]
    for k in range(n): f.append(f[-1]*q_(k*(k+6)-n*(n+6),(k+1)*(k+4)))
    return z*y*y*pol(f)
@lru_cache(None)
def F(n): return ex(E(n),z*y*y)
@lru_cache(None)
def d(n): return E(n).derivative()
def ex(a,b):
    q,r=divmod(a,b); assert r==0; return q
def int01(p): P=p.integral(); return P(q_(1))-P(q_(0))
@lru_cache(None)
def N2(n): return int01(ex(z*E(n)*E(n),2*y*y))    # int mu E^2 dx, mu dx = z dz/(2(1-z)^2)
# index with sign: +1 = a e^{-iwt}, -1 = conjugate
@lru_cache(None)
def KK(a,b): return 4*z*y*d(a[0])*d(b[0])-a[1]*b[1]*w(a[0])*w(b[0])*E(a[0])*E(b[0])
@lru_cache(None)
def QD(a,b):
    k=KK(a,b)
    W=ex(z*k+8*E(a[0])*E(b[0]),2*y*y).integral(); W=W-W(q_(0))
    D=k.integral(); D=one*D(q_(1))-D
    return ex(2*y*y*W,z)+D, D
@lru_cache(None)
def g(a,b):    # g = z(1-z)^2 f solves (L-nu^2) g = E_a E_b/z, i.e. -4[z(1-z)f''+(4-7z)f'] + (36-nu^2) f = (1-z)^2 F_a F_b
    nu=a[1]*w(a[0])+b[1]*w(b[0]); r=y*y*F(a[0])*F(b[0]); f=pol([0])
    for m in range(r.degree(),-1,-1):
        c=r[m]
        den=4*m*(m+6)+36-nu*nu
        if den==0:
            assert c==0; continue
        t=c/q_(den); mon=pol([0]*m+[1])*t; f+=mon
        r-= -4*(z*y*mon.derivative().derivative()+(4*one-7*z)*mon.derivative())+(36-nu*nu)*mon
    assert r==0
    return z*y*y*f
@lru_cache(None)
def C(n,j,k,l):     # coefficient of conj(c_j)c_k c_l in <E_n,S3>, target e^{-i w_n t}; KK(n,u) for the projection uses conj of n
    t=(n,-1); s=q_(0)
    for (p,r,u) in (((k,1),(l,1),(j,-1)),((j,-1),(k,1),(l,1)),((j,-1),(l,1),(k,1))):
        Q,D=QD(p,r)
        s+=int01(ex(z*Q*KK(t,u)+8*D*E(n)*E(u[0]),2*y*y))
        s+=3200*int01(ex(E(n)*E(u[0])*g(p,r),2*y*y))
    return s-336*int01(ex(E(n)*E(j)*E(k)*E(l),2*y*y))
def key(n,j,k,l):
    a,b=sorted((n,j)),sorted((k,l)); return tuple(a+b) if a<=b else tuple(b+a)
@lru_cache(None)
def v2(j,k):         # rational part of v_jk: (2/pi) int_0^{pi/2} Q_jk cos 2(j-k)x dx = coefficient; z=(1-T_1)/2
    Q=QD((j,-1),(k,1))[0]; m=abs(j-k)
    T0,T1=one,one-2*z
    for _ in range(m): T0,T1=T1,2*(one-2*z)*T1-T0
    p=Q*T0; s=q_(0); c=q_(1)           # (2/pi) int sin^{2i} = binom(2i,i)/4^i
    for i in range(p.degree()+1):
        s+=p[i]*c; c*=q_(2*i+1,2*i+2)
    return s
