"""Shrink a solution support to linearly independent columns: python3 shrink.py k E D  -> support_k{k}.pkl"""
from search import *
import pickle,sys
k=int(sys.argv[1]);E=int(sys.argv[2]);D=int(sys.argv[3])
sup=box(k,E,D)
sol,_=solve(k,sup)
S=sorted(sol,key=lambda c:(-c[0],key(c[1])))
# second solve at a different random point on S, then repeatedly drop
for it in range(6):
    sol,res=solve(k,S,wv=random.randrange(2,P),uv=random.randrange(2,P))
    assert sol
    S2=sorted(sol,key=lambda c:(c[0],key(c[1])))
    print(it,len(S),'->',len(S2))
    if len(S2)==len(S): break
    S=S2
pickle.dump(S,open(f'support_k{k}.pkl','wb'))
