# Proposition 2.1 in the form of Section 8 and the identity (8.4), exact fractions, standard library only. The potential terms vanish by their degree; the metric part is computed here.
from fractions import Fraction as Fr
import sys
def tr(p):
    while p and p[-1]==0: p.pop()
    return p
def add(*ps):
    n=max(len(p) for p in ps); return tr([sum((p[i] if i<len(p) else 0) for p in ps) for i in range(n)])
def mul(*ps):
    r=[Fr(1)]
    for p in ps:
        if not r or not p: return []
        q=[Fr(0)]*(len(r)+len(p)-1)
        for i,a in enumerate(r):
            for j,b in enumerate(p): q[i+j]+=a*b
        r=q
    return tr(r)
def sc(c,p): return tr([Fr(c)*a for a in p])
def d(p): return tr([i*p[i] for i in range(1,len(p))])
def integ(p): return [Fr(0)]+[a/(i+1) for i,a in enumerate(p)]
def ev1(p): return sum(p)
z=[Fr(0),Fr(1)]; y=[Fr(1),Fr(-1)]
def pw(p,n): return mul(*([p]*n)) if n else [Fr(1)]
w=mul(z,y,y)
def P(n):
    c=[Fr(1)]
    for k in range(n): c.append(c[-1]*Fr((-n+k)*(n+6+k),(4+k)*(k+1)))
    return c
om=lambda n:2*n+6
def lin(p): return add(mul(z,y,d(p)),mul([Fr(1),Fr(-3)],p))
def pair(a,b,sa,sb,c8=8):
    Pa,Pb=P(a),P(b); wa,wb=sa*om(a),sb*om(b)
    r1=add(sc(8,mul(lin(Pa),lin(Pb))), sc(-2*wa*wb,mul(z,y,Pa,Pb)))
    r=add(r1,sc(2*c8,mul(y,Pa,Pb)))
    I=integ(mul(z,pw(y,3),r1)); de=add([ev1(I)],sc(-1,I))
    J=integ(mul(z,z,y,r)); assert all(t==0 for t in J[:3]); M=J[3:]
    al=add(sc(-1,de),sc(-1,mul(z,z,y,y,M)))
    # momentum constraint, linearised: nu*A = -8(1-z)[z(wPa)' wb wPb + (a<->b)]
    nu=wa+wb
    lhs=sc(-nu,mul(z,z,y,y,M))
    rhs=sc(-8,mul(y,add(sc(wb,mul(z,d(mul(w,Pa)),w,Pb)),sc(wa,mul(z,d(mul(w,Pb)),w,Pa)))))
    mom=(add(lhs,sc(-1,rhs))==[])
    # identity (8.4)
    alz=add(mul(z,add([Fr(1)],sc(-1,mul(z,z))),M),sc(-2*c8,mul(z,pw(y,4),Pa,Pb)))
    return al,M,mom,(add(d(al),sc(-1,alz))==[])
def coef(idx,sg,l,c8=8):
    Om=sum(s*om(n) for s,n in zip(sg,idx)); tot=[]
    for c in range(3):
        a,b=[t for t in range(3) if t!=c]
        al,M,_,_=pair(idx[a],idx[b],sg[a],sg[b],c8); Pc=P(idx[c]); wc=sg[c]*om(idx[c])
        S=add(sc(-Om*wc-wc*wc,mul(al,Pc)),sc(4,mul(z,y,d(al),d(Pc))),mul([Fr(4),Fr(-12)],d(al),Pc),sc(-8,mul(z,y,y,M,Pc)))
        tot=add(tot,S)
    return ev1(integ(mul(pw(z,3),y,y,tot,P(l))))
N=int(sys.argv[1]) if len(sys.argv)>1 else 3
ok1=ok2=True; n1=0
for a in range(N+3):
    for b in range(a+1):
        for s in (1,-1):
            _,_,m,i=pair(a,b,1,s); n1+=1; ok1&=m; ok2&=i
print("momentum constraint and identity (8.4):",n1,"pairs",ok1,ok2)
bad=0;n2=0;bad2=0
for i in range(N+1):
    for j in range(i+1):
        for k in range(j+1):
            n2+=1; bad+=coef((i,j,k),(1,1,1),i+j+k+6)!=0
            for p,q,l in {(i,j,k),(j,k,i),(k,i,j)}: bad2+=coef((i+j+k+6,p,q),(1,-1,-1),l)!=0
print("(+++):",n2,"triples, nonzero:",bad,"  (+--) nonzero:",bad2)

co=[coef((0,0,0),(1,1,1),6,9),coef((0,0,0),(1,1,1),5),coef((0,0,0),(1,1,-1),0)]
print("controls that must be nonzero: potential with 9 for 8:",co[0]!=0,"  index l off by one:",co[1]!=0,"  type (++-), 000->0:",co[2]!=0)
ok=ok1 and ok2 and n1>0 and n2==20 and bad==0 and bad2==0 and all(x!=0 for x in co)
print("RESULT ALL CHECKS PASSED" if ok else "RESULT NOT ALL CHECKS PASSED"); sys.exit(0 if ok else 1)
