"""Exact check of a lower bound for the covering problem of G = PSU(4,3).2 (one of the three extensions).
usage: CORE=... [INNER=1] python3 verify.py rep.txt certificate.txt BOUND
Checks in exact rational arithmetic that every family of non-normal maximal subgroups covering
the outer coset G \\ N (INNER=1: covering all of G) has more than BOUND-1 members.
Only integers and fractions are used in the checks; floating point appears only in printing."""
import sys, os, numpy as np
from fractions import Fraction as Fr
from build import Model, CORE
import build
def need(c,msg):
    print(('ok    ' if c else 'FAIL  ')+msg, flush=True)
    if not c: sys.exit(1)
M=Model(sys.argv[1]); sz=M.sz; NONCORE=build.NONCORE; B=int(sys.argv[3])
print('classes of non-normal maximal subgroups (index):',sz,' core:',CORE,' inner rows:',os.environ.get('INNER')=='1')
print('orbitals on core + extra point:',M.K,' variables:',M.NV,' row classes:',len(M.rows()))
L,names=M.constraints(); obj=M.objective()
if len(sys.argv)>4:
    # sanity test (not needed for the proof): the averaged moment vector of the known cover satisfies every constraint
    chi=np.zeros(len(M.typ),int); chi[[int(x) for x in open(sys.argv[4]).read().split()]]=1
    c=np.concatenate([[1],chi[M.pos>0][np.argsort(M.pos[M.pos>0])]])
    P=np.outer(c,c); s_=np.bincount(M.lab.ravel(),weights=P.ravel(),minlength=M.K)
    z=[Fr(0)]*M.NV; cnt=[0]*M.NV
    for o in range(M.K):
        v=M.svar[o]
        if v>=0: z[v]+=Fr(int(s_[o])); cnt[v]+=int(M.size[o])
    z=[z[v]/cnt[v] if v<M.NY else Fr(0) for v in range(M.NV)]
    for t in NONCORE: z[M.uid[t]]=Fr(int(chi[M.typ==t].sum()))
    need(all(sum(v*z[k] for k,v in d.items())+c_>=0 for d,c_ in L),'sanity: averaged vector of the known cover (%d members) satisfies all %d linear constraints'%(chi.sum(),len(L)))
    need(sum(v*z[k] for k,v in obj.items())==chi.sum(),'sanity: objective of that vector = number of members')
lines=[l.split() for l in open(sys.argv[2]) if not l.startswith('#')]
D={l[0]:l[1:] for l in lines}
den=int(D['den_w'][0]); w=[int(x) for x in D['w']]; lam=[Fr(int(x),2**30) for x in D['lambda']]
need(len(w)==M.K and len(lam)==len(L) and all(l>=0 for l in lam),'certificate: %d coefficients of W, %d multipliers >= 0'%(len(w),len(lam)))
# the orbital matrices partition the core x core square and the transpose map is an involution
need((M.size.sum()==M.n*M.n) and all(M.tr[M.tr[o]]==o for o in range(M.K)),'orbitals partition the square, transposition is an involution')
p=M.structure_constants()
num=[0]*M.K
for a in range(M.K):
    if w[a]==0: continue
    for b in range(M.K):
        if w[b]==0: continue
        f=w[a]*w[b]; row=p[M.tr[a],b]
        for c in np.nonzero(row)[0]: num[c]+=f*int(row[c])
zeta=[Fr(x,den*den) for x in num]      # Z = W^T W = sum zeta_c A_c, positive semidefinite by construction
const,coef=M.pair_with(zeta)
r=[obj.get(v,Fr(0))-coef[v] for v in range(M.NV)]; c0=-const
for l,(d,c) in zip(lam,L):
    if l==0: continue
    for k2,v in d.items(): r[k2]-=l*v
    c0-=l*c
hi=[Fr(1)]*M.NY+[Fr(sz[t]) for t in NONCORE]
bound=c0+sum(min(Fr(0),r[v]*hi[v]) for v in range(M.NV))
print('      exact bound =',float(bound))
need(bound>B-1,'every such family has more than %d members, i.e. at least %d'%(B-1,B))
print('ALL CHECKS PASSED')
