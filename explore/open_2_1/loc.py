import numpy as np,collections,sys
from ortools.sat.python import cp_model
L=np.loadtxt('tl.txt',dtype=int); # q,9 nonisotropic (internal 0..819)
ln=[frozenset(l[1:]) for l in L]; q_of=L[:,0]
on=collections.defaultdict(list)
for i,l in enumerate(L):
    for x in l[1:]: on[x].append(i)
# orthogonal: from perp structure: rows (l,n): n in l^perp
import pickle; T,g,typ,pos,off=pickle.load(open('tl.pkl','rb'))
orth=collections.Counter()
for q,p in T.items():
    for l,l2 in p.items():
        for a in l:
            for b in l2: orth[(pos[a],pos[b])]+=1
adj=collections.defaultdict(set)
for (a,b),c in orth.items(): adj[a].add(b)
print('orth deg',set(len(v) for v in adj.values()))
n=280; N=sorted(adj[n]); 
loc=[i for i in range(len(L)) if set(L[i][1:])<=adj[n]]; print('plane',len(N),'tangents',len(loc))
ix={x:i for i,x in enumerate(N)}
tp=[(ix[a],ix[b]) for i in loc for a in L[i][1:] for b in L[i][1:] if a<b]; op=[(ix[a],ix[b]) for a in N for b in N if a<b and b in adj[a]]
print('tangent pairs',len(tp),'orth pairs',len(op),'other',63*31-len(tp)-len(op))
def opt(k,sense,Tfix=None):
    m=cp_model.CpModel(); x=[m.NewBoolVar('') for _ in range(63)]; m.Add(sum(x)==k)
    for i in loc: m.AddBoolOr([x[ix[a]] for a in L[i][1:]])
    y=[]
    for a,b in op:
        z=m.NewBoolVar(''); y.append(z)
        if sense=='min': m.AddBoolOr([x[a].Not(),x[b].Not(),z])
        else: m.AddImplication(z,x[a]); m.AddImplication(z,x[b])
    (m.Minimize if sense=='min' else m.Maximize)(sum(y))
    s=cp_model.CpSolver(); s.parameters.num_workers=2; s.parameters.max_time_in_seconds=12; st=s.Solve(m)
    return s.StatusName(st),(s.ObjectiveValue(),s.BestObjectiveBound()) if st in (2,4) else None
for k in range(7,14): print(k,opt(k,'min'),opt(k,'max'),flush=True)
