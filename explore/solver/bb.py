"""box solver with lazy constraints for a P3 problem"""
import hashlib, numpy as np, cvxpy as cp, pickle, time, sys, warnings, heapq; warnings.filterwarnings('ignore')
from sdp3 import *
from scipy.sparse import vstack
class Box:
    def __init__(s,P,verbose=True):
        s.P=P; P.ncq=[]; base,quads,ncq=lin2(P); s.bm=P.bm; s.qm=P.qm; s.Qs=[]; s.base=base; s.quads=quads; s.ncq=ncq   # quads: (nq,4,NV+1); ncq: nq x nnc coefficient
        s.NV=P.NV; s.nn=len(P.nc); s.nv=P.NV+s.nn; s.act=[]; s.seen=set()
        # moments with anchors: psd data
        s.psd=[]
        for A in P.A:
            varM2=np.array([P.V2[a,b] for a,b in A['rep']])
            for Q in P.blocks(A):
                m=Q.shape[1]; fl=A['lab'].ravel(); C=np.zeros((A['k'],m*m))
                for a in range(m):
                    for b in range(a,m): C[:,a*m+b]=np.bincount(fl,weights=np.outer(Q[:,a],Q[:,b]).ravel(),minlength=A['k'])
                    for b in range(a): C[:,a*m+b]=C[:,b*m+a]
                C=(C+C.reshape(-1,m,m).transpose(0,2,1).reshape(-1,m*m))/2
                X1=np.zeros((P.NV+1,m*m)); np.add.at(X1,A['var'],C); X2=np.zeros((P.NV+1,m*m)); np.add.at(X2,varM2,C)
                s.Qs.append((A['t'],1,Q)); s.Qs.append((A['t'],0,Q)); s.psd.append((m,X1)); s.psd.append((m,X2-X1))   # index -1 = const
        # functionals phi: list of (matrix row selectors) ; for each anchor and i-orbit
        s.phi=[]
        for A in P.A:
            VM=A['VM'];V2=P.V2;D=np.diag(V2);q=A['q']; seen=set()
            for i in range(P.n):
                k=tuple(np.concatenate([np.bincount(VM[i,F],minlength=P.NV)+1000*np.bincount(V2[i,F]+1,minlength=P.NV+1)[1:] for F in P.fib])) if i else 0
                if k in seen: continue
                seen.add(k); s.phi.append((A,i))
        if verbose: print('Box: vars',s.nv,'base',s.base.shape[0],'quads',s.quads.shape[0]//4,'psd',[m for m,_ in s.psd],'phi',len(s.phi),flush=True)
        s.w=np.zeros(s.nv)
        for t in range(P.T): s.w[P.x[t]]+=P.w[t]*len(P.fib[t])
        for t,(z,w_) in enumerate(P.nc): s.w[P.NV+t]=w_
        s.pool={}
    def mult(s,coef,c0):
        """rows for phi*(sum_t coef[t]*n_t + c0) >= 0, phi in products; returns array nv+1"""
        P=s.P; out=set(); J=[(np.array(F),coef[t]) for t,F in enumerate(P.fib) if coef[t]]
        for A,i in s.phi:
            VM=A['VM'];V2=P.V2;D=np.diag(V2);q=A['q']; NV=P.NV
            def sm(M,i): 
                v=np.zeros(NV+1)
                for F,c in J: np.add.at(v,M[i,F],c)
                v[M[i,i]]+=c0; return v
            T3=sm(VM,i); T2=sm(V2,i); TQ=sm(VM,0) 
            # VM[0,F]=E[xq x_j], VM[0,0]=xq ; V2[0,F]=x_j, V2[0,0]=-1 const ; VM[i,i]=E xq xi ; V2[i,i]=x_i
            T1=sm(V2,0)
            for v in ([T3,T2-T3,TQ-T3,T1-T2-TQ+T3] if i else [TQ,T1-TQ]):
                v=np.round(v,9)
                if np.abs(v).max()>0: out.add((v/np.abs(v).max()).tobytes())
        return np.array([np.frombuffer(b) for b in out])
    def boxrows(s,box,T=None):
        R=[]; nt=s.P.T
        for t,(lo,hi) in box.items():
            e=np.zeros(nt); e[t]=1
            for co,c in ((e,-lo),(-e,hi)):
                k=(t,c,co[t]); 
                if k not in s.pool: s.pool[k]=s.mult(co,c)
                R.append(s.pool[k])
        if T is not None:
            k=('T',T)
            if k not in s.pool: s.pool[k]=s.mult(-np.array(s.P.w,float),T)
            R.append(s.pool[k])
        return np.concatenate(R) if R else np.zeros((0,s.P.NV+1))
    def viol(s,yv,tol,maxn):
        x=np.r_[yv[:s.NV],1.0]; u=yv[s.NV:]; new=[]
        v=s.base@x; 
        for z in np.argsort(v)[:maxn]:
            if v[z]<-tol: new.append((v[z],(lambda b: np.r_[b[:-1],np.zeros(s.nn),b[-1]])(s.base[z].toarray().ravel()),('B',int(z))))
        if s.quads.shape[0]:
            F=(s.quads@x).reshape(-1,4); U=s.ncq@u; K=F<0; tot=U+np.where(K,F,0).sum(1); o=np.argsort(tot)
            for z in o[:maxn]:
                if tot[z]>=-tol: break
                f=s.quads[4*z:4*z+4].toarray()[K[z]].sum(0); new.append((tot[z],np.r_[f[:-1],s.ncq[z],f[-1]],('Q',int(z),sum(1<<k for k in range(4) if K[z][k]))))
        out=[];h=set()
        for val,c,mt in sorted(new,key=lambda t:t[0]):
            k=np.round(c,8).tobytes()
            if k in h: continue
            h.add(k); out.append((c,mt))
        return out,(min([n[0] for n in new]) if new else 0)
    def solve(s,box={},T=None,maxr=40,tol=1e-6,verbose=False,stop=None,keep=True,maxn=400,solver_opts={}):
        P=s.P; B=s.boxrows(box,T); val=None; act=list(s.act); XT=s.extra(s,box) if getattr(s,'extra',None) else None
        for r in range(maxr):
            y=cp.Variable(s.nv); cons=[y>=0,y[:P.NV]<=1]
            for t,(z,w_) in enumerate(P.nc): cons.append(y[P.NV+t]<=z)
            if act: A=np.array([c for c,_ in act]); cons.append(csr_matrix(A[:,:-1])@y+A[:,-1]>=0)
            if len(B): cons.append(csr_matrix(B[:,:-1])@y[:P.NV]+B[:,-1]>=0)
            if XT is not None and len(XT): cons.append(csr_matrix(XT[:,:-1])@y+XT[:,-1]>=0)
            pcs=[cp.reshape(csr_matrix(np.where(abs(X[:-1])>1e-11,X[:-1],0)).T@y[:P.NV]+X[-1],(m,m),order='C')>>0 for m,X in s.psd]; cons+=pcs; s.last=(act,pcs)
            pr=cp.Problem(cp.Minimize(s.w@y),cons); t0=time.time()
            try: pr.solve(solver=cp.CLARABEL,**solver_opts)
            except Exception as e: return None,None
            if y.value is None:
                if 'infeas' in pr.status: return 1e9,None
                return None,None
            val=pr.value; new,w=s.viol(y.value,tol,maxn)
            if verbose: print('  r',r,pr.status,round(val,4),'act',len(act),'new',len(new),round(w,6),round(time.time()-t0,1),flush=True)
            if act: sl=A[:,:-1]@y.value+A[:,-1]; act=[c for c,z in zip(act,sl) if z<0.05*max(1,np.abs(c[0]).max()) or r<2]
            if (stop is not None and val>stop) or not new: break
            act+=new
        s.act=act if keep else s.act
        cnt=[len(P.fib[t])*y.value[P.x[t]] for t in range(P.T)]; s.y=y.value
        return val,(cnt,list(y.value[P.NV:]))
def phirow(P,a,a2,js):
    '''E[(1-x_a)(1-x_a2)(1-sum_j x_j)] as vector over NV+1'''
    v=np.zeros(P.NV+1); V2=P.V2; D=np.diag(V2); NV=P.NV
    for i,c in ((NV,1),(D[a],-1),(D[a2],-1),(V2[a,a2],1)): v[i]+=c
    for j in js:
        t3=None
        for (x,y,z) in ((j,a,a2),(a,j,a2),(a2,j,a)):
            for A in P.A:
                if P.typ[x]==A['t']:
                    if x==A['q']: t3=A['VM'][y,z]
                    else: t3=A['VM'][P.move(A,x,y),P.move(A,x,z)]
                    break
            if t3 is not None: break
        for i,c in ((D[j],-1),(V2[a,j],1),(V2[a2,j],1),(t3,-1)): v[i]+=c
    return v
def mover(P):
    cache={}
    def move(A,x,y):
        k=(A['t'],x)
        if k not in cache:
            # element of G mapping x to q: BFS
            q=A['q']; T={x:np.arange(P.n)}; st=[x]
            while q not in T:
                nx=[]
                for p in st:
                    for g in P.gens:
                        r=int(g[p])
                        if r not in T: T[r]=g[T[p]]; nx.append(r)
                st=nx
            cache[k]=T[q]
        return cache[k][y]
    return move
def lin2(P):
    V2=P.V2; N=P.n; NV=P.NV; W=NV+1; D=np.diag(V2); base=[];seen=set(); bm=[]; qm=[]
    def add(ids,cs,meta=None):
        v=np.zeros(W); np.add.at(v,ids,cs); v=np.round(v,9); 
        if not np.abs(v[:-1]).max()>0: return
        k=hashlib.blake2b(v.astype(np.int8).tobytes(),digest_size=12).digest()
        if k not in seen: seen.add(k); base.append(csr_matrix(v.astype(np.float32))); bm.append(meta)
    for a,b in P.rep2:
        if a==0 or b==0 or a==b: continue
        v=V2[a,b]; xa,xb=V2[a,a],V2[b,b]
        add([xa,v],[1,-1],('L',((a,1),(b,0))));add([xb,v],[1,-1],('L',((a,0),(b,1))));add([v,xa,xb,NV],[1,-1,-1,1],('L',((a,0),(b,0))))
    for v,(ai,a,b) in P.trep.items():
        q=P.A[ai]['q']; qa,qb,ab,xq,xa,xb=V2[q,a],V2[q,b],V2[a,b],V2[q,q],V2[a,a],V2[b,b]
        for sg,(ids,cs) in zip(((1,1,0),(1,0,1),(0,1,1),(1,0,0),(0,1,0),(0,0,1),(0,0,0)),[([qa,v],[1,-1]),([qb,v],[1,-1]),([ab,v],[1,-1]),([xq,qa,qb,v],[1,-1,-1,1]),([xa,qa,ab,v],[1,-1,-1,1]),([xb,qb,ab,v],[1,-1,-1,1]),([xq,xa,xb,qa,qb,ab,v,NV],[-1,-1,-1,1,1,1,-1,1])]): add(ids,cs,('L',((q,sg[0]),(a,sg[1]),(b,sg[2]))))
    Q=[];QS=[];C=[];qs=set(); nn=len(P.nc)
    def bc(M):  # rows of var ids -> count vectors
        m=len(M); out=np.zeros((m,W)); np.add.at(out,(np.repeat(np.arange(m),M.shape[1]),M.ravel()),1.0); return out
    def unit(ids): out=np.zeros((len(ids),W)); out[np.arange(len(ids)),ids]=1; return out
    for ri,(R,ncr) in enumerate(zip(P.rows,P.ncrows)):
        nc=np.zeros(nn); 
        for t,c in ncr.items(): nc[t]=c/P.nc[t][0]
        for A in P.A:
            q=A['q']; VM=A['VM']; m=len(R); srt=np.sort(R,axis=1); hv=np.random.default_rng(5).integers(0,2**62,N,dtype=np.int64)
            hs=hv[srt].sum(1); od=np.argsort(hs); hso=hs[od]; assert (np.diff(hso)!=0).all(); r_=[];c_=[]
            for h in A['H'][:12]:
                im=hv[h[srt]].sum(1); ps=np.searchsorted(hso,im); assert (hso[ps]==im).all(); r_.append(np.arange(m)); c_.append(od[ps])
            kk,l=connected_components(coo_matrix((np.ones(m*len(r_)),(np.concatenate(r_),np.concatenate(c_))),shape=(m,m)),directed=False)
            _,fi=np.unique(l,return_index=True)
            for f in fi:
                rr=srt[f]; T3=VM[1:][:,rr]; T2=V2[1:][:,rr]
                _,ui=np.unique(np.c_[np.sort(T3,axis=1),np.sort(T2,axis=1),VM[0,1:],D[1:]],axis=0,return_index=True)
                i=ui+1; k=len(i); t3=bc(VM[i][:,rr]); t2=bc(V2[i][:,rr]); tq=bc(VM[0,rr][None]); t1=bc(D[rr][None]); qi=unit(VM[0,i]); xi=unit(D[i]); xq=unit(np.array([D[q]])); one=unit(np.array([NV]))
                f1=t3-qi; f2=t2-t3-xi+qi; f3=tq-t3-xq+qi; f4=t1-t2-tq+t3-one+xi+xq-qi
                G=np.stack([f1,f2,f3,f4],1); assert np.abs(G).max()<120
                if len(Q)>2000: QS.append(csr_matrix(np.array(Q).reshape(-1,W),dtype=np.float64)); Q=[]
                for z in range(k):
                    key=hashlib.blake2b(G[z].astype(np.int8).tobytes()+nc.tobytes(),digest_size=12).digest()
                    if key in qs: continue
                    qs.add(key)
                    if nc.any(): Q.append(G[z].astype(np.int8));C.append(nc);qm.append((A['t'],ri,tuple(int(e) for e in rr),int(i[z])))
                    else:
                        for w in range(4): add(np.arange(W),G[z][w],('R',A['t'],ri,tuple(int(e) for e in rr),int(i[z]),1<<w))
    P.bm=bm; P.qm=qm
    if Q: QS.append(csr_matrix(np.array(Q).reshape(-1,W),dtype=np.float64))
    return vstack(base).tocsr().astype(np.float64),(vstack(QS).tocsr() if QS else csr_matrix((0,W))),(np.array(C) if C else np.zeros((0,nn)))
