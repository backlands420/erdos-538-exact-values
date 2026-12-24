"""Independent check of table_change_points.jsonl for Erdos problem 538.
python check_table.py                exact check that every listed set is admissible and has the stated mass (no solver)
python check_table.py r Nlo Nhi      also re-proves optimality with OR-Tools CP-SAT (pip install ortools) for the change
                                     points in [Nlo,Nhi]; weights are the integers floor(10^8/a), so the proof is exact,
                                     and the second-best set must be dearer by at least |R| (each floor loses less than 1), which makes R the unique optimum."""
import sys,json,os
from fractions import Fraction as F
def prime_divisors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    return out+[n] if n>1 else out
PF={}
def pf(n):
    if n not in PF: PF[n]=prime_divisors(n)
    return PF[n]
def constraints(N,r):
    """tuples of all a<=N with a*p=m, for every m having more than r of them. m=a*q with q prime; q<=N suffices,
    because a*q=b*p with p!=q forces q|b, so q<=N."""
    primes=[q for q in range(2,N+1) if pf(q)==[q]]; C={}
    for a in range(1,N+1):
        if len(pf(a))<r: continue
        for q in primes:
            m=a*q
            if m in C: continue
            C[m]=tuple(m//p for p in sorted(set(pf(a))|{q}) if m//p<=N)
    return {c for c in C.values() if len(c)>r}
def solve(C,r,forbid):
    from ortools.sat.python import cp_model
    used=sorted({a for c in C for a in c}); m=cp_model.CpModel(); y={a:m.NewBoolVar(str(a)) for a in used}
    for c in C: m.Add(sum(y[a] for a in c)>=len(c)-r)
    if forbid: m.AddBoolOr([y[a].Not() for a in forbid])   # drops `forbid` and its (dearer) supersets
    m.Minimize(sum(10**8//a*y[a] for a in used)); s=cp_model.CpSolver(); s.parameters.num_workers=4; s.parameters.max_time_in_seconds=300
    st=s.Solve(m)
    if st==cp_model.INFEASIBLE: return None,None
    if st!=cp_model.OPTIMAL: return 'timeout',None
    R=[a for a in used if s.Value(y[a])]; return R,sum(10**8//a for a in R)
T=[json.loads(l) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'table_change_points.jsonl'))]
if len(sys.argv)==1:
    for r,top in ((2,500),(3,3000),(4,10000)):
        S=[t for t in T if t['r']==r]; primes=[q for q in range(2,top+1) if pf(q)==[q]]; C={}
        for a in range(1,top+1):
            if len(pf(a))>=r:
                for q in primes:
                    if a*q not in C: C[a*q]=sorted(a*q//p for p in set(pf(a))|{q} if a*q//p<=top)
        C=[c for c in C.values() if len(c)>r]
        for t,end in zip(S,[u['N']-1 for u in S[1:]]+[top]):      # the set listed at N serves every N'<=end
            R=set(t['removed']); assert max(R)<=t['N'] and sum((F(1,a) for a in R),F(0))==F(t['removed_mass'])
            assert all(sum(a<=end and a not in R for a in c)<=r for c in C),(r,t['N'])
        print(f"r={r}: {len(S)} sets admissible with the stated masses, valid for every N<={top}",flush=True)
else:
    r,lo,hi=map(int,sys.argv[1:])
    for t in T:
        if t['r']==r and lo<=t['N']<=hi:
            C=constraints(t['N'],r); R,V=solve(C,r,None)
            if R=='timeout': print(t['N'],'timeout'); continue
            Q,U=solve(C,r,R); ok= R==t['removed'] and (Q is None or (Q!='timeout' and U>=V+len(R)))
            print(t['N'],'optimal and unique' if ok else ('timeout' if Q=='timeout' else 'MISMATCH'),flush=True)
