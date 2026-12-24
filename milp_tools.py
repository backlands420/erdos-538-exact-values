"""0/1 program: choose the cheapest set to REMOVE from {1..N}; cost of a is 1/a."""
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix
def milps(C,r,extra,tl):
    used=sorted({a for c in C for a in c}); ix={a:i for i,a in enumerate(used)}
    rows=[];cols=[];b=[];val=[]
    for i,c in enumerate(C):
        for a in c: rows.append(i);cols.append(ix[a]);val.append(1)
        b.append(len(c)-r)
    for f in extra:
        i=len(b)
        for a in f: rows.append(i);cols.append(ix[a]);val.append(-1)
        b.append(1-len(f))
    A=csr_matrix((val,(rows,cols)),shape=(len(b),len(used)),dtype=float); w=1000/np.array(used)
    k=milp(w,constraints=LinearConstraint(A,np.array(b,float),np.inf),integrality=np.ones(len(used)),bounds=Bounds(0,1),options=dict(time_limit=tl,mip_rel_gap=0))
    if k.status!=0: return None,k.status
    return [used[i] for i in range(len(used)) if k.x[i]>.5],k.mip_node_count
def ok(C,r,R):
    R=set(R); return all(sum(a in R for a in c)>=len(c)-r for c in C)
