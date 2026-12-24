import json,re,math,csv
from fractions import Fraction as F
from tw import clauses
from gen import *
T=[json.loads(l) for l in open('../table_change_points.jsonl')]
S=1<<44; out={}
for f in ('dp_results.txt',):
    for l in open(f):
        m=re.match(r'(\d):(\d+) supersets_min=(-?\d+) Rsum=(\d+) nonsup_min=(\d+) time=([\d.]+).*width=(\d+)',l); out[int(m[1]),int(m[2])]=tuple(map(int,m.group(3,4,5)))+(float(m[6]),int(m[7]))
bad=0;gd=[];mg={}
for t in T:
    k=(t['r'],t['N']); assert sum(F(1,a) for a in t['removed'])==F(t['removed_mass'])
    if k not in out: print("missing",k);bad+=1;continue
    a,rs,b,tm,w=out[k]
    if a!=rs: print("R not min among supersets?",k)
    if b-rs<=len(t['removed']): print("NOT PROVED",k);bad+=1
    g=(b-rs)/S; gd.append((abs(g-t['second_best_gap']),k)); mg[k[0]]=min(mg.get(k[0],9),g)
print("instances",len(out),"unproved/missing",bad,"max |gap-claimed|",max(gd),"min gap by r",mg,"total time",sum(o[3] for o in out.values()),"max width",max(o[4] for o in out.values()))
top={2:500,3:3000,4:10000}; W={}
P=sieve(10000)
for r in (2,3,4):
    t=[x for x in T if x['r']==r]
    assert not clauses(t[0]['N']-1,r)
    for N in range(1,t[0]['N']): W[r,N]=F(0)
    for i,x in enumerate(t):
        end=t[i+1]['N']-1 if i+1<len(t) else top[r]; R=set(x['removed']); assert max(R)<=x['N']
        assert all(R&c for c in clauses(end,r)),(r,x['N'])
        if i+1<len(t): assert not all(R&c for c in clauses(end+1,r)); assert F(t[i+1]['removed_mass'])>F(x['removed_mass'])
        for N in range(x['N'],end+1): W[r,N]=F(x['removed_mass'])
print("feasibility between change points OK; W known for",len(W))
# csv
H=[0.0]; 
from decimal import Decimal,getcontext; getcontext().prec=30
h=[Decimal(0)]
for n in range(1,10001): h.append(h[-1]+Decimal(1)/n)
mx=[0,0,0];rows=0;odd=[]
for d in csv.DictReader(open('../M_values.csv')):
    r,N=int(d['r']),int(d['N']);rows+=1; w=Decimal(W[r,N].numerator)/W[r,N].denominator; M=h[N]-w
    v=list(d.values()); mx[0]=max(mx[0],abs(Decimal(v[2])-w)); mx[1]=max(mx[1],abs(Decimal(v[3])-M))
    if N>1:
        c=float(M)*math.log(math.log(N))/math.log(N)
        if abs(c-float(v[4]))>6e-7: odd.append((r,N,v[4],c))
print("csv rows",rows,"max errors",mx[:2],"col5 mismatches",odd)
for r in (2,3,4): N=top[r]; w=W[r,N]; M=float(h[N])-float(w); print(r,N,float(w),M,M*math.log(math.log(N))/math.log(N))
