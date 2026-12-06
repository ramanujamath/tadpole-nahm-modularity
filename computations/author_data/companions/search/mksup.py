import itertools,sys
def sup(k,caps,D,rev=True):
    n=2*k+1; out=[]
    ops=range(2*k,0,-1) if rev else range(1,2*k+1)
    for i in ops:
        for b in itertools.product(*[range(c+1) for c in caps]):
            if sum(b)<=D: out.append((i,b))
    return out
if __name__=='__main__':
    k=int(sys.argv[1]); caps=list(map(int,sys.argv[2].split(','))); D=int(sys.argv[3])
    S=sup(k,caps,D)
    with open(sys.argv[4],'w') as f:
        for i,b in S: f.write(f"{i} {' '.join(map(str,b))}\n")
    print(len(S))
