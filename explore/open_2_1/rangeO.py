# 3-pt SDP (exact m, p) range of the number of orthogonal / tangent pairs
from bb import *; from tl import *
n,g,typ,pos,off=load(FN,[5,6]); T=tangents(); L=np.array([[q]+sorted(l) for q,p in T.items() for l in p])
P=P3(n,g,typ,[1,1],[pos[L]],[0,1],verbose=False); B=Box(P,verbose=False)
F=P.fib[1]; a=int(F[0]); cnt=np.bincount(P.V2[a,F],minlength=P.NV); print('nonisotropic suborbits',[(int(v),int(cnt[v])) for v in np.nonzero(cnt)[0]])
vo=[v for v in np.nonzero(cnt)[0] if cnt[v]==63][0]; vt=[v for v in np.nonzero(cnt)[0] if cnt[v]==224][0]
w0=B.w.copy()
for m in (70,75,80,85,89):
    r=[]
    for v,c in ((vo,63),(vt,224)):
        for s in (1,-1):
            B.w=np.zeros_like(w0); B.w[v]=s*540*c/2; x=B.solve({0:(0,0),1:(m,m)}); r.append(None if x[0] is None else round(s*x[0],1))
    print(m,'orth pairs',r[:2],'tangent pairs',r[2:],'| per plane k=%.2f orth %.2f..%.2f tan %.2f..%.2f'%(63*m/540,*(6*z/540 for z in r[:2]),*(9*z/540 for z in r[2:])) if None not in r else r,flush=True)
