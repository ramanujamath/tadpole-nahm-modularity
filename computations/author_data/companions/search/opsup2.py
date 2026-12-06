import itertools,sys
from count import count
def caps_for(k,i,dadd=4,far=2):
    n=2*k+1; c=[]
    for j in range(n):
        if j==n-1: c.append(min(k,3+max(0,(i-3)//2)))
        elif j==0: c.append(0 if i==1 else 1)
        elif j==i: c.append(0)
        elif abs(j-i)==1: c.append(1)
        else: c.append(far)
    return c, i+dadd
def gen(k,path,**kw):
    tot=0
    with open(path,'w') as f:
        for i in range(2*k,0,-1):
            caps,D=caps_for(k,i,**kw)
            for b in itertools.product(*[range(x+1) for x in caps]):
                if sum(b)<=D:
                    f.write(f"{i} {' '.join(map(str,b))}\n"); tot+=1
    return tot
if __name__=='__main__':
    k=int(sys.argv[1]); dadd=int(sys.argv[2])
    if len(sys.argv)>3: print(gen(k,sys.argv[3],dadd=dadd))
    else: print(sum(count(*caps_for(k,i,dadd=dadd)) for i in range(1,2*k+1)))
