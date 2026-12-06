"""Like recon_fast.py, but evaluates each prime once (cached in cache_<tag>_<p>.pkl) and reuses
the same points for the denominator and for the interpolation of y = D x."""
import sys,flint,random,pickle,os,time
from array import array
from fractions import Fraction
from math import lcm,gcd
from csolve import *
k=int(sys.argv[1]); sup=sys.argv[2]; mode=sys.argv[3]; N=int(sys.argv[4]); NY=int(sys.argv[5]); out=sys.argv[6]; tag=sys.argv[7]
S=read_sup(sup); n=len(S); idx={c:i for i,c in enumerate(S)}
PR=[2**31-1,2**31-19,2**31-61,2**31-69,2**31-85,2**31-99]
uval=lambda w:1 if mode=='zero' else w
xs=list(range(3,3+NY))
def ratrecon(a,p):
    r0,r1,t0,t1=p,a%p,0,1
    while r1*r1*2>p:
        q=r0//r1; r0,r1=r1,r0-q*r1; t0,t1=t1,t0-q*t1
    return Fraction(r1,t1)
def evals(p):
    fn=f'cache_{tag}_{p}.pkl'
    E=pickle.load(open(fn,'rb')) if os.path.exists(fn) else {}
    E={x:(r if isinstance(r,array) else array('I',r)) for x,r in E.items()}
    for x in xs:
        if x in E: continue
        sol=csolve(k,sup,x,uval(x),p); assert sol is not None
        row=array('I',bytes(4*n))
        for c,v in sol.items(): row[idx[c]]=v
        E[x]=row
        if len(E)%10==0: pickle.dump(E,open(fn,'wb')); print(p,'evaluated',len(E),flush=True)
    pickle.dump(E,open(fn,'wb')); return E
def vinv(pts,p):
    V=flint.nmod_mat(len(pts),len(pts),p)
    for a,x in enumerate(pts):
        t=1
        for j in range(len(pts)): V[a,j]=t; t=t*x%p
    return V.inv()
def mat(E,pts,p,scale=None):
    Y=flint.nmod_mat(len(pts),n,p)
    for a,x in enumerate(pts):
        s=scale(x) if scale else 1
        row=E[x]
        for j in range(n):
            if row[j]: Y[a,j]=row[j]*s%p
    return Y
def denom(E,p):
    pts=xs[:N]; C=vinv(pts,p)*mat(E,pts,p)
    mod=flint.nmod_poly([1],p)
    for x in pts: mod=mod*flint.nmod_poly([-x,1],p)
    den=flint.nmod_poly([1],p)
    for j in range(n):
        f=flint.nmod_poly([int(C[i,j]) for i in range(N)],p)
        r0,r1=mod,f; t0,t1=flint.nmod_poly([0],p),flint.nmod_poly([1],p)
        while r1.degree()>=N//2:
            qq,r=divmod(r0,r1); r0,r1=r1,r; t0,t1=t1,t0-qq*t1
        if t1.degree()>0:
            d=t1/t1.coeffs()[-1]; den=den*d//den.gcd(d)
    return [int(x) for x in den.coeffs()]
def crt_list(lists):
    M=1
    for p,_ in lists: M*=p
    L=len(lists[0][1]); out=[]
    for t in range(L):
        x=0
        for p,l in lists:
            Mi=M//p; x=(x+l[t]*Mi*pow(Mi,-1,p))%M
        out.append(ratrecon(x,M))
    return out
def to_int(c):
    L=lcm(*[f.denominator for f in c]); c=[int(f*L) for f in c]; g=0
    for x in c: g=gcd(g,x)
    c=[x//g for x in c]
    return c if c[-1]>0 else [-x for x in c]
# phase 1: denominator
Dfile=out+'.D'
mon=[]; D=None; prev=None; t=0
if os.path.exists(Dfile): D=pickle.load(open(Dfile,'rb'))
while not os.path.exists(Dfile):
    p=PR[t]; E=evals(p); mon.append((p,denom(E,p))); t+=1
    assert len(set(len(l) for _,l in mon))==1
    cand=to_int(crt_list(mon)) if len(mon)>1 else None
    print('primes',t,'deg D',len(mon[0][1])-1,'candidate stable' if cand and cand==prev else '',flush=True)
    if cand and cand==prev: D=cand; break
    prev=cand
assert D is not None
pickle.dump(D,open(Dfile,'wb')); print('D =',D,flush=True)
# phase 2: y = D x
res=[]; cert=None; M=1
for t,p in enumerate(PR):
    E=evals(p)
    C=vinv(xs,p)*mat(E,xs,p,scale=lambda x:sum(c*pow(x,i,p) for i,c in enumerate(D))%p)
    top=max((i for j in range(n) for i in range(NY-1,-1,-1) if int(C[i,j])),default=0) if False else None
    for j in range(0,n):
        for i in range(NY-30,NY):
            assert int(C[i,j])==0, 'y has degree too close to NY: increase NY'
    res.append((p,C)); M*=p
    if t==0: continue
    new=[]
    for j in range(n):
        cc=[]
        for i in range(NY):
            x=0
            for pp,q in res:
                Mi=M//pp; x=(x+int(q[i,j])*Mi*pow(Mi,-1,pp))%M
            cc.append(ratrecon(x,M))
        while cc and cc[-1]==0: cc.pop()
        new.append(cc)
    print('prime',t+1,'CRT done',flush=True)
    if new==cert: break
    cert=new
L=lcm(*[v.denominator for c in cert for v in c])
cert={S[j]:[int(v*L) for v in cert[j]] for j in range(n)}; D=[x*L for x in D]
print('D =',D,'cleared',L,'primes used',len(res))
pickle.dump((D,cert),open(out,'wb'))
