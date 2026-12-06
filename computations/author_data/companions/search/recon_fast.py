"""Exact reconstruction at u=1 ('zero') or u=w ('half') of the unique solution on a support:
y(w) = D(w) x(w), D in Z[w] primitive; coefficients of y rational-reconstructed by CRT.
Interpolation by one inverse-Vandermonde matrix product (python-flint nmod_mat)."""
import sys,flint,random,pickle
from fractions import Fraction
from math import lcm,gcd
from csolve import *
k=int(sys.argv[1]); sup=sys.argv[2]; mode=sys.argv[3]; N=int(sys.argv[4]); out=sys.argv[5]
S=read_sup(sup); n=len(S); idx={c:i for i,c in enumerate(S)}
PR=[2**31-1,2**31-19,2**31-61,2**31-69,2**31-85,2**31-99,2**31-105,2**31-151,2**31-159,2**31-171,2**31-181,2**31-217]
uval=lambda w:1 if mode=='zero' else w
def ratrecon(a,p):
    r0,r1,t0,t1=p,a%p,0,1
    while r1*r1*2>p:
        q=r0//r1; r0,r1=r1,r0-q*r1; t0,t1=t1,t0-q*t1
    return Fraction(r1,t1)
def values(p,xs):
    Y=flint.nmod_mat(len(xs),n,p)
    for a,x in enumerate(xs):
        sol=csolve(k,sup,x,uval(x),p); assert sol is not None
        for c,v in sol.items(): Y[a,idx[c]]=v
    return Y
def vinv(xs,p):
    V=flint.nmod_mat(len(xs),len(xs),p)
    for a,x in enumerate(xs):
        t=1
        for j in range(len(xs)): V[a,j]=t; t=t*x%p
    return V.inv()
def coeffs_of(C,col,L):
    return [int(C[i,col]) for i in range(L)]
def denom(p):
    xs=list(range(3,3+N)); C=vinv(xs,p)*values(p,xs)   # column j: coefficients of interpolant
    mod=flint.nmod_poly([1],p)
    for x in xs: mod=mod*flint.nmod_poly([-x,1],p)
    den=flint.nmod_poly([1],p)
    for j in range(n):
        f=flint.nmod_poly(coeffs_of(C,j,N),p)
        r0,r1=mod,f; t0,t1=flint.nmod_poly([0],p),flint.nmod_poly([1],p)
        while r1.degree()>=N//2:
            qq,r=divmod(r0,r1); r0,r1=r1,r; t0,t1=t1,t0-qq*t1
        if t1.degree()>0:
            d=t1/t1.coeffs()[-1]; den=den*d//den.gcd(d)
    return [int(x) for x in den.coeffs()]
Dp=[]
for p in PR[:3]:
    c=[ratrecon(x,p) for x in denom(p)]
    L=lcm(*[f.denominator for f in c]); c=[int(f*L) for f in c]
    g=0
    for x in c: g=gcd(g,x)
    c=[x//g for x in c]
    if c[-1]<0: c=[-x for x in c]
    Dp.append(c)
assert Dp[0]==Dp[1]==Dp[2], Dp
D=Dp[0]; print('deg D =',len(D)-1,'D =',D,flush=True)
NY=N+len(D)+5
res=[]; cert=None; M=1
for t,p in enumerate(PR):
    xs=list(range(3,3+NY)); Y=values(p,xs)
    for a,x in enumerate(xs):
        dv=sum(c*pow(x,i,p) for i,c in enumerate(D))%p
        for j in range(n): Y[a,j]=int(Y[a,j])*dv%p
    C=vinv(xs,p)*Y
    polys=[[int(C[i,j]) for i in range(NY)] for j in range(n)]
    xo=random.randrange(10**6,10**8); Yo=values(p,[xo]); dv=sum(c*pow(xo,i,p) for i,c in enumerate(D))%p
    assert all(sum(cc*pow(xo,i,p) for i,cc in enumerate(polys[j]))%p==int(Yo[0,j])*dv%p for j in range(0,n,max(1,n//200)))
    res.append((p,polys)); M*=p
    new=[]
    for j in range(n):
        cc=[]
        for i in range(NY):
            x=0
            for pp,q in res:
                Mi=M//pp; x=(x+q[j][i]*Mi*pow(Mi,-1,pp))%M
            cc.append(ratrecon(x,M))
        while cc and cc[-1]==0: cc.pop()
        new.append(cc)
    mx=max((max(abs(v.numerator),v.denominator) for c in new for v in c),default=0)
    print('prime',t+1,'max size digits',len(str(mx)),flush=True)
    if new==cert: break
    cert=new
L=lcm(*[v.denominator for c in cert for v in c])
cert={S[j]:[int(v*L) for v in cert[j]] for j in range(n)}; D=[x*L for x in D]
print('cleared denominator',L,'stable after',len(res),'primes')
pickle.dump((D,cert),open(out,'wb'))
