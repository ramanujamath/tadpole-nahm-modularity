import sys
from functools import lru_cache
def count(caps,D):
    @lru_cache(None)
    def f(i,d):
        if i==len(caps): return 1
        return sum(f(i+1,d-e) for e in range(min(caps[i],d)+1))
    return f(0,D)
if __name__=="__main__":
  k=5
  for caps,D in [([1,2,2,2,2,2,3,3,3,3,5],16),([1,2,2,2,2,2,3,3,3,3,5],15),([1,2,2,2,2,2,2,3,3,3,5],16),([1,1,2,2,2,2,2,3,3,3,5],16),([1,2,2,2,2,2,3,3,3,3,5],14)]:
      print(caps,D,2*k*count(caps,D))
