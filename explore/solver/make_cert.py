"""Finds the certificates (floating point; not part of the proof).  Works on the output of the exploratory solver
(explore/bb.py): the SDP is solved there, its dual matrices are split into squares, and the final multipliers come from an LP
over the exact inequalities of model.py / cases.py."""
import sys, numpy as np, time
from fractions import Fraction as Fr
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from model import PHI
from make_ref import count_ref
SC=2**9
def fl(v): return np.array([float(z) for z in v])
class Gen:
    def __init__(s,S,B): s.S,s.B,s.M=S,B,S.M; s.cache={}
    def desc(s,meta):
        P=s.B.P; core=s.M.core
        if meta[0]=='B':
            m=s.B.bm[meta[1]]
            if m[0]=='L': return ('L',tuple(sorted((int(a),int(e)) for a,e in m[1])))
            _,t,ri,rr,i,mask=m; return ('R',core[t],s.S.rowids[ri],rr,i,mask)
        t,ri,rr,i=s.B.qm[meta[1]]; return ('R',core[t],s.S.rowids[ri],rr,i,meta[2])
    def vec(s,d,job,extra):
        M=s.M
        if d[0]=='X': return extra[d[1]]
        if d in s.cache: return s.cache[d]
        if d[0]=='L': v=M.ineq_L(sorted(d[1],key=lambda z:0))
        elif d[0]=='R': v=M.ineq_R(d[1],d[3],d[4],d[5],s.S.pairs[d[2]]['cnt'])
        elif d[0]=='C': v=M.ineq_C(d[1],d[2],d[3],*count_ref(M,d[4],job))
        elif d[0]=='S': v=M.ineq_S(d[1],d[2],np.array(d[3]))
        if d[0]!='C': s.cache[d]=v
        return v
def squares(B,core,scale,tol=1e-7):
    out=[]; act,pcs=B.last
    for (t,e,Q),c in zip(B.Qs,pcs):
        Z=c.dual_value; Z=(Z+Z.T)/2; w,V=np.linalg.eigh(Z)
        for k in range(len(w)):
            if w[k]>tol: v=Q@V[:,k]; v=v/np.abs(v).max(); out.append((core[t],e,tuple(np.round(v*scale).astype(np.int64).tolist())))
    return out
class Res: pass
def lp(vecs,w,hi,W):
    A=csr_matrix(np.array([np.where(np.abs(v)>0,v,0) for v in vecs])); b=np.asarray(A[:,-1].todense()).ravel()
    r=linprog(w[:-1],A_ub=-A[:,:-1],b_ub=b,bounds=[(0,h) for h in hi],method='highs',options=dict(time_limit=60))
    if r.status==0: return r
    import cvxpy as cp                                  # interior point fallback
    y=cp.Variable(W-1); c=A[:,:-1]@y+b>=0; p=cp.Problem(cp.Minimize(w[:-1]@y),[c,y>=0,y<=np.array(hi,float)]); p.solve(solver=cp.CLARABEL)
    q=Res(); q.status=0 if y.value is not None else 9; q.x=y.value; q.fun=p.value; q.ineqlin=Res(); q.ineqlin.marginals=-np.maximum(np.asarray(c.dual_value).ravel(),0) if y.value is not None else None
    return q
def certify(G,job,verbose=True):
    for sc,mr in ((2**16 if G.S.name!='2_3' else None,8),(2**18,15)):
        c,x=certify1(G,job,verbose,mr,sc)
        if c is not None and x>job['T']: return c,x
    return c,x
def certify1(G,job,verbose,maxround,SC):
    B,M,S=G.B,G.M,G.S; T=job['T']; box={M.core.index(t):b for t,b in job['box'].items()}; t0=time.time()
    r=B.solve(box,T=T if not job.get('noT') else None,maxr=25,keep=False)
    if r[0] is None or r[0]>1e8: r=B.solve(box,T=None,maxr=25,keep=False)
    if r[0] is None or r[0]>1e8 : return None,'sdp fail'
    sdp=r[0]; extra=S.extra(job); SC=SC or (2**9 if sdp-T>0.2 else 2**16); D=[('X',k) for k in extra]
    D+=list(dict.fromkeys(G.desc(m) for _,m in B.last[0]))
    refs=[] if job.get('noT') else [('T',)]
    refs+=[(k,t) for t in job['box'] for k in ('lo','hi')]
    seen=set()
    phis=[]
    for A,i in B.phi: phis.append((M.core[A['t']],int(i)))
    C=[]
    for ref in refs:
        for t,i in phis:
            for k in ((0,1,2,3) if i else (0,3)):
                d=('C',t,i,k,ref); C.append(d)
    D+=C; D+=[('S',)+q for q in squares(B,M.core,SC)]
    w=fl(S.weights(job)); vec=lambda d:fl(G.vec(d,job,extra)); V=[];K=[]; seen=set()
    def push(ds):
        for d in ds:
            v=vec(d); n=np.abs(v).max()
            if n==0: continue
            h=np.round(v/n,10).tobytes()
            if h in seen: continue
            seen.add(h); V.append(v/n); K.append((d,n))
    # start from the inequalities that are nearly tight at the SDP solution; the others are added when violated
    P=B.P; yM=np.zeros(M.W); yM[M.one]=1
    for a,A in enumerate(P.A):
        t=M.core[A['t']]; m=M.A[t]; 
        for o,(p,q) in enumerate(m['rep']): yM[m['var'][o]]=B.y[A['VM'][p,q]]
    yM[M.NY:M.one]=B.y[P.NV:]
    rest=[]; first=[]
    for d in D:
        if d[0] in 'SX': first.append(d); continue
        v=vec(d); n=np.abs(v).max()
        if n==0: continue
        (first if v@yM/n<3e-5 else rest).append(d)
    R=np.array([vec(d)/np.abs(vec(d)).max() for d in rest]) if rest else np.zeros((0,M.W)); inR=np.ones(len(rest),bool)
    push(first); res=None
    for it_ in range(maxround+4):
        res=lp(V,w,M.hi,M.W)
        if res.status!=0: return None,'lp status %d'%res.status
        if verbose: print('   job',job.get('mode'),'sdp %.4f lp %.4f cuts %d %.0fs'%(sdp,res.fun,len(V),time.time()-t0),flush=True)
        if res.fun>T+min(0.5*(sdp-T),0.02)+1e-6: break
        # separate: squares from violated blocks
        y=np.r_[res.x,1.0]; z=R@y; bad=np.where((z<-1e-9)&inR)[0]; bad=bad[np.argsort(z[bad])][:600]; new=[rest[k] for k in bad]; inR[bad]=False
        for t,e,Q in B.Qs:
            A=M.A[M.core[t]]; Y=y[A['VM']]; Y=Y if e else y[M.V2]-Y; X=Q.T@Y@Q; lam,U=np.linalg.eigh((X+X.T)/2)
            for k in range(len(lam)):
                if lam[k]<-1e-9: v=Q@U[:,k]; v/=np.abs(v).max(); new.append(('S',M.core[t],e,tuple(np.round(v*SC).astype(np.int64).tolist())))
        if it_<maxround+3: push(new)
    lam=-res.ineqlin.marginals; cert=[]
    keep=[k for k in range(len(V)) if lam[k]>1e-9]
    cert=[(int(round(lam[k]/K[k][1]*2**80)),K[k][0]) for k in keep]   # multipliers over 2^80
    b=bound(G,job,cert,extra)
    return cert,float(b)
def bound(G,job,cert,extra):
    M=G.M; r=G.S.weights(job).copy(); D=2**80; acc=np.zeros(M.W,object)
    for l,d in cert: acc=acc+l*G.vec(d,job,extra)
    acc=np.array([Fr(z)/D for z in acc]); r=r-acc; c=r[M.one]
    return c+sum(min(Fr(0),r[k]*int(M.hi[k])) for k in range(M.one))
