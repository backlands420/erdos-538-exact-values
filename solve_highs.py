# Output: one line per N. `W` and `gap` are called removed_mass and second_best_gap in table_change_points.jsonl,
# which keeps only the N where W changes.
# Usage: python solve_highs.py r Nlo Nhi out.jsonl time_limit   (needs numpy, scipy>=1.9)
import sys,json,time
from milp_tools import milps,ok
def primes(n):
    return [q for q in range(2,n+1) if all(q%k for k in range(2,int(q**.5)+1))]
from fractions import Fraction as F
r,lo,hi,out,tl=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),sys.argv[4],float(sys.argv[5])
P=primes(hi); om=[0]*(hi+1)
for p in P:
    for k in range(p,hi+1,p): om[k]+=1
cons={}; prev=None; f=open(out,'w')
for N in range(1,hi+1):
    new=[]
    if om[N]>=r:   # m=pN has >r prime divisors only if omega(N)>=r
        for p in P:
            if om[N]+(N%p!=0)>r: cons.setdefault(p*N,[]).append(N); new.append(p*N)
    if N<lo: continue
    if prev is not None and all(len(cons[m])-r<=sum(a in S for a in cons[m]) for m in new): d=dict(r=r,N=N,removed=prev['removed'],W=prev['W'],same=True)
    else:
        t=time.time(); C=sorted({tuple(v) for v in cons.values() if len(v)>r}); 
        if not C: R=[];g=None
        else:
            R,k=milps(C,r,[],tl)
            if R is None: f.write(json.dumps(dict(r=r,N=N,fail=k))+'\n'); f.flush(); prev=None; continue
            assert ok(C,r,R); Q,k=milps(C,r,[R],tl)
            g=float(sum(F(1,a) for a in Q)-sum(F(1,a) for a in R)) if Q else 'none:%s'%k
        d=dict(r=r,N=N,removed=R,W=str(sum((F(1,a) for a in R),F(0))),gap=g,nc=len(C),t=round(time.time()-t,2))
    prev=d; S=set(d['removed']); f.write(json.dumps(d)+'\n'); f.flush()
f.write('"END"\n')
