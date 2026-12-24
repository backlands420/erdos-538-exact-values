import sys,json
from tw import clauses
r,lo,hi=map(int,sys.argv[1:4]); step=int(sys.argv[4]) if len(sys.argv)>4 else 1; off=int(sys.argv[5]) if len(sys.argv)>5 else 0
T=[json.loads(l) for l in open('../table_change_points.jsonl')]
T=[t for t in T if t['r']==r and lo<=t['N']<=hi][off::step]
for t in T:
    cl=clauses(t['N'],r); print(f"{r}:{t['N']}",len(cl))
    for c in cl: print(len(c),*sorted(c))
    print(len(t['removed']),*t['removed'],flush=True)
