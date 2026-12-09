"""Find a solution of identity (6.5) modulo p at numerical (w,u): pure-Python sparse column echelon.
box(k,E,D): unknown monomials of P_i with a_0 exponent <= 1, other exponents <= E, total degree <= D.
Usage: python3 search.py k E D"""
import itertools, sys, time, random
P=2**31-1
def qbin_poly(n,r):
    # q-binomial as polynomial in q (list), exact integer
    from functools import reduce
    num=[1]
    def mul(a,b):
        c=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): c[i+j]+=x*y
        return c
    for i in range(r): num=mul(num,[1]+[0]*(n-i-1)+[-1])
    den=[1]
    for i in range(r): den=mul(den,[1]+[0]*i+[-1])
    # exact division
    q=[0]*(len(num)-len(den)+1); num=num[:]
    for i in range(len(q)-1,-1,-1):
        q[i]=num[i+len(den)-1]//den[-1]
        for j,d in enumerate(den): num[i+j]-=q[i]*d
    assert all(x==0 for x in num)
    return q
def setup(k,wv,uv,p=P):
    q=wv*wv%p
    def ev(poly,x): return sum(c*pow(x,i,p) for i,c in enumerate(poly))%p
    n=2*k+1
    tgt={}
    def add(d,m,c):
        c%=p
        if c: 
            v=(d.get(m,0)+c)%p
            if v: d[m]=v
            else: d.pop(m,None)
    m=[0]*n; m[2*k]=1
    for h in range(k): m[2*h+1]+=2
    add(tgt,tuple(m),pow(wv,k*k,p)*pow(uv,k,p))
    cc=wv*pow(uv,-1,p)%p
    for j in range(k+1):
        A=(-1)**j*pow(q,(k-j)*(k-j-1)//2,p)*ev(qbin_poly(k+j,2*j),q)
        poch=1
        for s in range(j): poch=poch*(1+cc*pow(q,s,p))%p
        mm=[1]*n; mm[2*k]+=j
        add(tgt,tuple(mm),-A*poch)
    def col(i,beta):
        d={}
        b=list(beta)
        if i<2*k:
            c=pow(uv,2,p) if i%2==1 else pow(uv,-2,p)
            m1=b[:]; m1[i-1]+=1; m1[i+1]+=1; add(d,tuple(m1),1)
            m2=m1[:]; m2[i]+=1; add(d,tuple(m2),-1)
            m3=b[:]; m3[i]+=2; add(d,tuple(m3),-c*pow(q,b[i],p))
        else:
            m1=b[:]; m1[2*k-1]+=1; add(d,tuple(m1),1)
            m2=m1[:]; m2[2*k]+=1; add(d,tuple(m2),-1)
            m3=b[:]; m3[2*k]+=1; add(d,tuple(m3),-pow(wv*uv,-1,p)*pow(q,b[2*k],p))
        return d
    return tgt,col
def key(m): return (sum(m),m)
def solve(k,support,wv=12345,uv=6789,p=P,verbose=True):
    tgt,col=setup(k,wv,uv,p)
    basis={}  # pivot -> (vec, comb)
    t=time.time(); n=0
    for (i,beta) in support:
        v=col(i,beta); comb={(i,beta):1}
        while v:
            pv=max(v,key=key)
            if pv in basis:
                bv,bc=basis[pv]; f=v[pv]*pow(bv[pv],-1,p)%p
                for mm,c in bv.items():
                    x=(v.get(mm,0)-f*c)%p
                    if x: v[mm]=x
                    else: v.pop(mm,None)
                for mm,c in bc.items():
                    x=(comb.get(mm,0)-f*c)%p
                    if x: comb[mm]=x
                    else: comb.pop(mm,None)
            else:
                basis[pv]=(v,comb); break
        n+=1
    v=dict(tgt); comb={}
    while v:
        pv=max(v,key=key)
        if pv not in basis: break
        bv,bc=basis[pv]; f=v[pv]*pow(bv[pv],-1,p)%p
        for mm,c in bv.items():
            x=(v.get(mm,0)-f*c)%p
            if x: v[mm]=x
            else: v.pop(mm,None)
        for mm,c in bc.items():
            x=(comb.get(mm,0)+f*c)%p
            if x: comb[mm]=x
            else: comb.pop(mm,None)
    if verbose: print(f'k={k}: {len(support)} unknowns, rank {len(basis)}, residual {len(v)} terms, {time.time()-t:.1f}s',flush=True)
    return (comb if not v else None), v
def box(k,E,D,a0=(0,1)):
    n=2*k+1; out=[]
    for i in range(1,2*k+1):
        for beta in itertools.product(*([a0]+[range(E+1)]*(n-1))):
            if sum(beta)<=D: out.append((i,beta))
    return out
if __name__=='__main__':
    k=int(sys.argv[1]);E=int(sys.argv[2]);D=int(sys.argv[3])
    sol,res=solve(k,box(k,E,D))
    if sol: print('solution support',len(sol))
