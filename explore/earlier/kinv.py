"""Exact integer programs for K-invariant covers of the outer rows (exploration; found the covers in data/).
usage: python3 kinv.py DIR [names]   (DIR holds rows.pkl from common.py and subs.txt from export.g)"""
import numpy as np, pickle, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
W=sys.argv[1]
D=pickle.load(open(W+'/rows.pkl','rb')); sz=D['sz']; off=D['off']; N=off[-1]
typ=np.searchsorted(off,np.arange(N),side='right')-1
RT=[r['rows'] for r in D['R']]
def subs():
    out=[];cur=None
    for l in open(W+'/subs.txt'):
        w=l.split()
        if w[0]=='sub': cur=dict(name=w[1],size=int(w[2]),gens=[]); out.append(cur)
        else: cur['gens'].append(np.array(list(map(int,w[1:])),dtype=np.int32))
    return out
def orbits_lab(n,maps):
    lab=np.arange(n)
    invs=[]
    for m in maps:
        inv=np.empty_like(m); inv[m]=np.arange(n); invs.append(inv)
    while True:
        new=lab.copy()
        for m,inv in zip(maps,invs):
            new=np.minimum(new,new[m]); new=np.minimum(new,new[inv])
        new=new[new]
        if (new==lab).all(): return lab
        lab=new
def row_maps(rows,gens):
    key=lambda A: np.ascontiguousarray(A).view(np.dtype((np.void,A.dtype.itemsize*A.shape[1]))).ravel()
    order=np.argsort(key(rows)); ks=key(rows)[order]
    maps=[]
    for g in gens:
        im=np.sort(g[rows],axis=1).astype(rows.dtype); k=key(im); pos=np.searchsorted(ks,k); assert (ks[pos]==k).all()
        maps.append(order[pos])
    return maps
def solve(K,time_limit=300,verbose=False,ub_types=None):
    gens=K['gens']
    plab=orbits_lab(N,gens); pu,pinv,pcnt=np.unique(plab,return_inverse=True,return_counts=True)
    nv=len(pu); A_rows=[]
    for rows in RT:
        rl=orbits_lab(len(rows),row_maps(rows,gens)); reps=np.unique(rl)
        for r in rows[reps]: A_rows.append(np.unique(pinv[r]))
    A_rows=list({tuple(a):None for a in A_rows}.keys())
    indptr=np.cumsum([0]+[len(a) for a in A_rows]); idx=np.concatenate(A_rows)
    A=csr_matrix((np.ones(len(idx)),idx,indptr),shape=(len(A_rows),nv))
    ub=np.ones(nv)
    if ub_types is not None: ub=np.isin(typ[pu],ub_types).astype(float)
    res=milp(pcnt.astype(float),constraints=LinearConstraint(A,lb=1),integrality=np.ones(nv),bounds=Bounds(np.zeros(nv),ub),
             options=dict(time_limit=time_limit,disp=verbose))
    return res,nv,len(A_rows),pu,pcnt
if __name__=='__main__':
    S=subs(); sel=sys.argv[2:]; best=None
    for K in S:
        if sel and K['name'] not in sel: continue
        t=time.time(); res,nv,nr,pu,pcnt=solve(K,time_limit=300)
        comp=None
        if res.x is not None:
            x=np.round(res.x).astype(int); comp=np.bincount(typ[pu],weights=pcnt*x,minlength=len(sz)).astype(int).tolist()
        print(K['name'],K['size'],'vars',nv,'rows',nr,'obj',res.fun,'bound',getattr(res,'mip_dual_bound',None),res.status,comp,round(time.time()-t,1),flush=True)
