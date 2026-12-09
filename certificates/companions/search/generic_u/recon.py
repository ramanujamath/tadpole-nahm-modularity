"""Usage: python3 recon.py k support.pkl A B NW NU out.pkl   (k=3: A=B=8, NW=48, NU=22).
Exact reconstruction of the unique solution on a support S, times D(w,u) = (1-w^2) w^A u^B.
Evaluates the mod-p solution on a grid, interpolates in w then u (Newton), CRT over primes."""
from search import *
import pickle,sys,flint,random
def newton(xs,ys,p):
    N=len(xs); coef=list(ys)
    for j in range(1,N):
        for i in range(N-1,j-1,-1): coef[i]=(coef[i]-coef[i-1])*pow(xs[i]-xs[i-j],-1,p)%p
    # expand to monomial basis
    f=[coef[-1]]
    for i in range(N-2,-1,-1):
        g=[0]*(len(f)+1)
        for t,c in enumerate(f): g[t+1]=(g[t+1]+c)%p; g[t]=(g[t]-xs[i]*c)%p
        g[0]=(g[0]+coef[i])%p; f=g
    return f
def evalp(f,x,p): 
    r=0
    for c in reversed(f): r=(r*x+c)%p
    return r
def recon_mod(k,S,p,A,B,NW,NU,mult):
    ws=list(range(3,3+NW)); us=list(range(5,5+NU))
    grid={}
    for uv in us:
        for wv in ws:
            sol,res=solve(k,S,wv=wv,uv=uv,p=p,verbose=False)
            assert sol is not None
            m=mult(wv,uv,p)
            grid[(wv,uv)]={c:sol.get(c,0)*m%p for c in S}
    out={}
    for c in S:
        # interpolate in w for each u, then in u for each w-degree
        rows=[newton(ws,[grid[(wv,uv)][c] for wv in ws],p) for uv in us]
        L=max(len(r) for r in rows)
        rows=[r+[0]*(L-len(r)) for r in rows]
        poly={}
        for dw in range(L):
            col=newton(us,[r[dw] for r in rows],p)
            for du,v in enumerate(col):
                if v: poly[(dw,du)]=v
        out[c]=poly
    return out,grid
if __name__=='__main__':
    k=int(sys.argv[1]); S=pickle.load(open(sys.argv[2],'rb'))
    A=int(sys.argv[3]);B=int(sys.argv[4]);NW=int(sys.argv[5]);NU=int(sys.argv[6])
    mult=lambda w,u,p:(1-w*w)*pow(w,A,p)*pow(u,B,p)%p
    primes=[2**31-1,2**31-19,2**31-61]
    res=[]
    for p in primes:
        out,_=recon_mod(k,S,p,A,B,NW,NU,mult); res.append(out)
        # check at a random off-grid point
        wv,uv=random.randrange(10**6,10**7),random.randrange(10**6,10**7)
        sol,_=solve(k,S,wv=wv,uv=uv,p=p,verbose=False); m=mult(wv,uv,p)
        bad=sum(1 for c in S if sum(v*pow(wv,a,p)*pow(uv,b,p) for (a,b),v in out[c].items())%p!=sol.get(c,0)*m%p)
        print('prime',p,'off-grid mismatches',bad,'max w-deg',max((a for c in S for (a,b) in out[c]),default=0),'max u-deg',max((b for c in S for (a,b) in out[c]),default=0),flush=True)
    # CRT + symmetric lift
    from math import prod
    M=prod(primes); cert={}
    for c in S:
        keys=set().union(*[r[c].keys() for r in res]); poly={}
        for key_ in keys:
            x=0
            for p,r in zip(primes,res):
                Mi=M//p; x=(x+r[c].get(key_,0)*Mi*pow(Mi,-1,p))%M
            if x>M//2: x-=M
            if x: poly[key_]=x
        cert[c]=poly
    print('max |coef| digits',max(len(str(abs(v))) for c in cert for v in cert[c].values()))
    pickle.dump((A,B,cert),open(sys.argv[7],'wb'))
