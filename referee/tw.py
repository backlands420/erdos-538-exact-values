import sys
from gen import *
P=sieve(10000)
def clauses(N,r): return {frozenset(c) for S in sets_fast(N,r,P) for c in combinations(sorted(S),r+1)}
def reduce(cl,forced=None):
    """weighted hitting set reductions with weights 1/a (all distinct => domination is strict)"""
    cl=set(cl);taken=set()
    while True:
        ch=False
        inc=defaultdict(set)
        for c in cl:
            for v in c: inc[v].add(c)
        drop=set()
        for a in inc:
            c=min(inc[a],key=len)
            for b in c:
                if b!=a and b>a and b not in drop and inc[a]<=inc[b]: drop.add(a);break   # b cheaper, hits all that a hits
        if drop:
            cl={c-drop for c in cl};ch=True
            assert frozenset() not in cl
        un={v for c in cl if len(c)==1 for v in c}
        if un: taken|=un; cl={c for c in cl if not c&un};ch=True
        # clause domination
        s=sorted(cl,key=len);keep=[];byv=defaultdict(list)
        for c in s:
            if any(k<c for v in c for k in byv[v]): ch=True;continue
            keep.append(c)
            for v in c: byv[v].append(c)
        cl=set(keep)
        if not ch: return taken,cl
def order(cl):
    adj=defaultdict(set)
    for c in cl:
        for v in c: adj[v]|=c-{v}
    w=0;o=[]
    while adj:
        def fill(v):
            n=list(adj[v]); return sum(1 for i in range(len(n)) for j in range(i) if n[j] not in adj[n[i]])
        v=min(adj,key=lambda v:(fill(v),len(adj[v]),v))
        n=adj.pop(v);w=max(w,len(n));o.append(v)
        for x in n: adj[x]|=n-{x};adj[x].discard(v)
    return w,o
if __name__=="__main__":
    for r,N in ((2,100),(2,200),(2,300),(2,400),(2,500),(3,1000),(3,2000),(3,3000),(4,5000),(4,10000)):
        t,cl=reduce(clauses(N,r)); print(r,N,"forced",len(t),"left clauses",len(cl),"vars",len(set().union(*cl)) if cl else 0,"width",order(cl)[0],flush=True)
