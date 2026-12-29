"""Sanity test (not part of the proof): the averaged moments of concrete families of members satisfy the inequalities.
usage: python3 sanity.py 2_2|2_3 rep.txt cover.txt certificates.gz [number of certificates]
Families: the known cover (without the socle), and enlarged random subfamilies that still meet all outer rows.  Inequalities of kinds
L, R, S are checked for each family; kind C (total) with T = size of the family; kind X with the exact counts as box."""
import sys, random, numpy as np
from fractions import Fraction as Fr
from cases import Setup
import certio
name,rep,cov,crt=sys.argv[1:5]; nc=int(sys.argv[5]) if len(sys.argv)>5 else 6
S=Setup(name,rep); M=S.M; N=sum(M.sz); rnd=random.Random(5)
def moments(F):
    chi=np.r_[1,F[M.glob[1:]]].astype(np.int64); y=[Fr(0)]*M.W; s=np.zeros(M.NY); c=np.zeros(M.NY)
    for t in M.core:
        A=M.A[t]; vm=A['VM'].ravel(); c+=np.bincount(vm,minlength=M.NY)*len(M.fib[t])
        for p in M.fib[t]:
            if chi[p]: g=np.empty(M.n,int); g[A['Ti'][int(p)]]=chi; s+=np.bincount(vm,weights=np.outer(g,g).ravel(),minlength=M.NY)
    y=np.r_[s/c,[F[M.off[t]:M.off[t+1]].sum() for t in M.nc],1.0]; return y
F0=np.zeros(N,int)
for l in open(cov):
    if not l.startswith('#'):
        for z in l.split(): F0[int(z)]=1
fams=[F0]
for _ in range(2):      # greedy random family meeting all rows used
    F=np.zeros(N,int)
    for r in ([k for k in range(len(S.orb))]):
        R=S.orb[r][1]
        while True:
            bad=np.nonzero(~F[R].any(1))[0]
            if len(bad)==0: break
            for i in rnd.sample(bad.tolist(),min(8,len(bad))): 
                if not F[R[i]].any(): F[rnd.choice(R[i].tolist())]=1
    fams.append(F)
ys=[moments(F) for F in fams]; print('family sizes',[int(F.sum()) for F in fams])
for k in range(len(fams)):
    F,y=fams[k],ys[k]; worst=0; n=0; box={t:(int(F[M.off[t]:M.off[t+1]].sum()),)*2 for t in M.core}
    tot=int(sum(b[0] for b in box.values()))
    ex=S.extra(dict(T=tot,box=box,mode=''))
    for nm,v in ex.items():
        val=float(sum(float(a)*b for a,b in zip(v,y))); worst=min(worst,val/max(1,max(abs(float(a)) for a in v))); n+=1
    for i,(job,lines) in enumerate(certio.read(crt)):
        if i>=nc: break
        for f in lines:
            if f[1]=='X': continue
            d=certio.parse(M,f[1:])
            if d[0]=='C':
                ref=d[4]; cls,sg,c=([t for t in M.core],-1,tot) if ref[0]=='T' else ([ref[1]],1 if ref[0]=='lo' else -1,box[ref[1]][0]); v=M.ineq_C(d[1],d[2],d[3],cls,sg,c)
            elif d[0]=='L': v=M.ineq_L(d[1])
            elif d[0]=='R': v=M.ineq_R(d[1],d[3],d[4],d[5],S.pairs[d[2]]['cnt'])
            else: v=M.ineq_S(d[1],d[2],d[3])
            v=v.astype(float); val=v@y/max(1,np.abs(v).max()); worst=min(worst,val); n+=1
    print('family %d: %d inequalities, smallest normalised value %.2e'%(k,n,worst),'ok' if worst>-1e-6 else 'FAIL',flush=True)
