import itertools as it,numpy as np
from ortools.sat.python import cp_model
# GF(4): 0,1,2=w,3=w^2
mul=[[0]*4 for _ in range(4)]
lg={1:0,2:1,3:2};ex=[1,2,3]
for a in (1,2,3):
    for b in (1,2,3): mul[a][b]=ex[(lg[a]+lg[b])%3]
con=[0,1,3,2]
def h(u,v):
    r=0
    for a,b in zip(u,v): r^=mul[a][con[b]]
    return r
pts=[v for v in it.product(range(4),repeat=4) if any(v) and next(x for x in v if x)==1]
def norm(v):
    f=next(x for x in v if x); i=ex[(-lg[f])%3]; return tuple(mul[i][x] for x in v)
idx={p:i for i,p in enumerate(pts)}
iso=[p for p in pts if h(p,p)==0]
L=set()
for q in iso:
    for n in pts:
        if h(n,n) and h(q,n)==0: L.add(frozenset([idx[n]]+[idx[norm(tuple(a^mul[c][b] for a,b in zip(q,n)))] for c in range(4)]))
print(len(iso),len(L),set(map(len,L)))
m=cp_model.CpModel();x=[m.NewBoolVar(str(i)) for i in range(85)]
for l in L: m.AddBoolOr([x[i] for i in l])
m.Minimize(sum(x));s=cp_model.CpSolver();s.parameters.max_time_in_seconds=60;s.parameters.num_workers=4
print(s.StatusName(s.Solve(m)),s.ObjectiveValue(),s.BestObjectiveBound(), sum(s.Value(x[idx[p]]) for p in iso))
