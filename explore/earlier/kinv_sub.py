import sys, numpy as np
W=sys.argv[1]; rcl=[int(x) for x in sys.argv[2].split(',')]; ub=[int(x) for x in sys.argv[3].split(',')]; sel=sys.argv[4:]
sys.argv=[sys.argv[0],W]
import kinv
kinv.RT=[kinv.RT[k] for k in rcl]
best={}
for K in kinv.subs():
    if sel and K['name'] not in sel: continue
    res,nv,nr,pu,pcnt=kinv.solve(K,time_limit=60,ub_types=ub)
    comp=np.bincount(kinv.typ[pu],weights=pcnt*np.round(res.x),minlength=len(kinv.sz)).astype(int).tolist() if res.x is not None else None
    print(K['name'],K['size'],nv,res.fun,res.mip_dual_bound,comp,flush=True)
