"""Generic 3-point SDP for G-symmetric weighted covering problems.
Problem(n,gens,typ,w,rows): points 0..n-1, perms gens, class typ, weights w[class], rows list of int arrays (full orbits)."""
import numpy as np, random, itertools as it, time, cvxpy as cp, scipy.sparse as sps
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
def inv(a): b=np.empty_like(a); b[a]=np.arange(len(a)); return b
def orbitals(n,gens):
    I=np.arange(n*n); i,j=I//n,I%n
    r=np.concatenate([I]*len(gens)); c=np.concatenate([g[i]*n+g[j] for g in gens])
    k,lab=connected_components(coo_matrix((np.ones(len(r),np.int8),(r,c)),shape=(n*n,n*n)),directed=False)
    _,first=np.unique(lab,return_index=True); o=np.argsort(first); rl=np.empty(k,int); rl[o]=np.arange(k)
    return k,rl[lab].reshape(n,n),np.sort(first)
class P3:
    def __init__(s,n,gens,typ,w,rows,anchors,nsch=int(__import__("os").environ.get("NSCH","30")),seed=1,verbose=True,nc=(),ncrows=None):
        # internal points: 0 border, 1..n
        s.n=N=n+1; s.gens=[np.concatenate([[0],g+1]) for g in gens]; s.typ=np.concatenate([[-1],typ]); s.w=w
        s.rows=[np.array(R)+1 for R in rows]; s.nc=list(nc); s.ncrows=ncrows or [{} for _ in rows]; s.T=max(typ)+1
        s.fib=[np.where(s.typ==t)[0] for t in range(s.T)]
        s.k2,s.lab2,f=orbitals(N,s.gens); s.rep2=[(x//N,x%N) for x in f]
        # second moment vars: symmetric orbitals; ('one') for (0,0)
        s.v2=np.full(s.k2,-1); nv=0
        def cano(a,b):
            if a==0: a=b
            if b==0: b=a
            return a,b
        for o,(a,b) in enumerate(s.rep2):
            if a==0 and b==0: continue
            a,b=cano(a,b); o1=min(s.lab2[a,b],s.lab2[b,a])
            if s.v2[o1]<0:
                s.v2[o1]=nv; nv+=1
            s.v2[o]=s.v2[o1]
        s.NV2=nv; s.x=[s.v2[s.lab2[F[0],F[0]]] for F in s.fib]
        s.V2=s.v2[s.lab2]           # matrix of var ids (-1 for constant one)
        # anchors
        s.A=[]
        rnd=random.Random(seed); tinv={}
        for t in anchors:
            q=int(s.fib[t][0]); T={q:np.arange(N)}; st=[q]
            while st:
                p=st.pop()
                for g in s.gens:
                    r=int(g[p])
                    if r not in T: T[r]=g[T[p]]; st.append(r)
            assert len(T)==len(s.fib[t])
            Ti={a:inv(x) for a,x in T.items()}; S=[]; keys=sorted(T)
            for _ in range(nsch):
                p=rnd.choice(keys); g=s.gens[rnd.randrange(len(s.gens))]; h=Ti[int(g[p])][g[T[p]]]; assert h[q]==q; S.append(h)
            # random products for better generation
            k,lab,f=orbitals(N,S)
            s.A.append(dict(t=t,q=q,H=S,k=k,lab=lab,rep=[(x//N,x%N) for x in f])); tinv[t]=(len(s.A)-1,Ti)
            if verbose: print('anchor class',t,'orbitals',k,flush=True)
        # third moments: union find on (anchor, orbital)
        off=np.cumsum([0]+[A['k'] for A in s.A]); par=np.arange(off[-1])
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        kind={}
        for ai,A in enumerate(s.A):
            q=A['q']
            for o,(a,b) in enumerate(A['rep']):
                S=sorted({x for x in (q,a,b) if x!=0})
                if len(S)<=2: kind[off[ai]+o]=('2',int(s.V2[S[0],S[-1]])); continue
                kind[off[ai]+o]=None
                for pm in it.permutations((q,a,b)):
                    tt=s.typ[pm[0]]
                    if tt not in tinv: continue
                    bi,Ti=tinv[tt]; g=Ti[int(pm[0])]; o2=off[bi]+s.A[bi]['lab'][g[pm[1]],g[pm[2]]]
                    x,y=find(off[ai]+o),find(o2)
                    if x!=y: par[x]=y
        roots={}
        vid=np.full(off[-1],-1)
        for u,kd in kind.items():
            if kd is not None: vid[u]=kd[1]
            else:
                r=find(u); vid[u]=roots.setdefault(r,s.NV2+len(roots))
        s.NV=s.NV2+len(roots); s.trep={}
        for ai,A in enumerate(s.A):
            A['var']=vid[off[ai]:off[ai+1]]; A['VM']=A['var'][A['lab']]
            for o,(a,b) in enumerate(A['rep']):
                v=A['var'][o]
                if v>=s.NV2 and v not in s.trep: s.trep[v]=(ai,a,b)
        if verbose: print('n',N,'vars2',s.NV2,'vars',s.NV,flush=True)
    def lin(s): 
        """Sherali-Adams + rows (degree 1,2) + rows times anchor products"""
        rowsC=[];rhs=[];seen=set()
        s.NE=0; s.U0=s.NV; s.E0=s.NV+len(s.nc)
        def add(ids,cs,c0,more=None):
            d=dict(more) if more else {}
            for i,c in zip(ids,cs):
                if i==-1: c0+=c
                else: d[i]=d.get(i,0)+c
            d={k:v for k,v in d.items() if abs(v)>1e-12}
            key=(tuple(sorted(d.items())),c0)
            if key in seen or not d: return
            seen.add(key); rowsC.append(d); rhs.append(c0)
        V2=s.V2
        for a,b in s.rep2:
            if a==0 or b==0 or a==b: continue
            v=V2[a,b]; xa,xb=V2[a,a],V2[b,b]
            add([xa,v],[1,-1],0);add([xb,v],[1,-1],0);add([v,xa,xb],[1,-1,-1],1)
        for v,(ai,a,b) in s.trep.items():
            A=s.A[ai]; q=A['q']; qa,qb,ab,xq,xa,xb=V2[q,a],V2[q,b],V2[a,b],V2[q,q],V2[a,a],V2[b,b]
            for ids,cs,c0 in [([qa,v],[1,-1],0),([qb,v],[1,-1],0),([ab,v],[1,-1],0),([xq,qa,qb,v],[1,-1,-1,1],0),([xa,qa,ab,v],[1,-1,-1,1],0),([xb,qb,ab,v],[1,-1,-1,1],0),([xq,xa,xb,qa,qb,ab,v],[-1,-1,-1,1,1,1,-1],1)]: add(ids,cs,c0)
        N=s.n
        for R,ncr in zip(s.rows,s.ncrows):
            ncd={s.U0+t:c/s.nc[t][0] for t,c in ncr.items()}
            r=R[0]; add([V2[j,j] for j in r],[1]*len(r),-1,ncd)
            # x_i(S-1), (1-x_i)(S-1)
            for i in range(1,N):
                add([V2[i,j] for j in r]+[V2[i,i]],[1]*len(r)+[-1],0,ncd)
                add([V2[j,j] for j in r]+[V2[i,j] for j in r]+[V2[i,i]],[1]*len(r)+[-1]*len(r)+[1],-1,ncd)
            for A in s.A:
                q=A['q']; VM=A['VM']; D=np.diag(V2)
                # orbits of H on rows
                m=len(R); srt=np.sort(R,axis=1); hv=np.random.default_rng(5).integers(0,2**62,N,dtype=np.int64)
                hs=hv[srt].sum(1); od=np.argsort(hs); hso=hs[od]; assert (np.diff(hso)!=0).all()
                r_=[];c_=[]
                for h in A['H'][:12]:
                    im=hv[h[srt]].sum(1); ps=np.searchsorted(hso,im); assert (hso[ps]==im).all()
                    r_.append(np.arange(m)); c_.append(od[ps])
                kk,l=connected_components(coo_matrix((np.ones(m*len(r_)),(np.concatenate(r_),np.concatenate(c_))),shape=(m,m)),directed=False)
                _,fi=np.unique(l,return_index=True)
                for f in fi:
                    rr=srt[f]; L=len(rr); z=np.zeros(L)
                    T3=VM[1:][:,rr]; T2=V2[1:][:,rr]; TQ=VM[0,rr]; T1=D[rr]
                    allk=np.sort(T3,axis=1); 
                    u,ui=np.unique(np.c_[allk,np.sort(T2,axis=1),VM[0,1:],D[1:]],axis=0,return_index=True)
                    for i0 in ui:
                        i=i0+1; t3=T3[i0];t2=T2[i0]; qi=VM[0,i]; xi=D[i]; xq=D[q]
                        o=np.ones(L); m4=[None]*4
                        if ncd:
                            e=[s.E0+s.NE+h for h in range(4)]; s.NE+=4; m4=[{h:1} for h in e]
                            dd={h:-1 for h in e}; dd.update(ncd); rowsC.append(dd); rhs.append(0)
                        add(np.r_[t3,qi],np.r_[o,-1],0,m4[0])
                        add(np.r_[t2,t3,xi,qi],np.r_[o,-o,-1,1],0,m4[1])
                        add(np.r_[TQ,t3,xq,qi],np.r_[o,-o,-1,1],0,m4[2])
                        add(np.r_[T1,t2,TQ,t3,xi,xq,qi],np.r_[o,-o,-o,o,1,1,-1],-1,m4[3])
        return rowsC,rhs
    def blocks(s,A,seed=3):
        N=s.n; k=A['k']; dg=A['lab'][np.arange(N),np.arange(N)]; A['osz']=np.bincount(dg,minlength=k)[dg]; fl=A['lab'].ravel(); rng=np.random.default_rng(seed)
        c=rng.standard_normal(k); Z=c[A['lab']]; Z=Z+Z.T; w,V=np.linalg.eigh(Z)
        out=[];sig=set();i=0
        while i<N:
            j=i
            while j<N and w[j]-w[i]<1e-7: j+=1
            Ue=V[:,i:j]; pr=(Ue*Ue).sum(1); szs=np.array([A.get('osz')[x] for x in range(N)]) if A.get('osz') is not None else np.ones(N)
            ok=np.where(pr>1e-3*pr.max())[0]; p0=ok[np.argmin(szs[ok]*1e6-pr[ok])]; v=Ue@Ue[p0]; v/=np.linalg.norm(v)
            B=np.zeros((N,k)); 
            for x in range(N): B[x]=np.bincount(A['lab'][x],weights=v,minlength=k)
            G_=np.random.default_rng(9).standard_normal((k,min(k,60))); U,sv,_=np.linalg.svd(B@G_,full_matrices=False); Q=U[:,sv>1e-8*sv[0]]; assert Q.shape[1]<50 or k<=60
            ky=(Q.shape[1],tuple(np.round(np.sort(np.linalg.eigvalsh(Q.T@Z@Q)),5))); i=j
            if ky in sig: continue
            sig.add(ky); out.append(Q)
        return out
    def solve(s,extra=None,verbose=False,**kw):
        L,c0=s.lin(); ri=[];ci=[];vv=[]
        for k,d in enumerate(L):
            for j,v in d.items(): ri.append(k);ci.append(j);vv.append(v)
        Am=csr_matrix((vv,(ri,ci)),shape=(len(L),s.E0+s.NE)); b=np.array(c0,float); s.Am,s.b=Am,b
        X=cp.Variable(Am.shape[1]); x=X[:s.NV]; cons=[Am@X+b>=0,X>=0,x<=1]
        for A in s.A or [None]:
            if A is None:
                A=dict(lab=s.lab2,k=s.k2,var=None,rep=s.rep2)
            bl=s.blocks(A); print('blocks',[q.shape[1] for q in bl],flush=True)
            varM2=np.array([s.V2[a,b] for a,b in A['rep']])
            for Q in bl:
                m=Q.shape[1]
                def mk(sets):
                    C=np.zeros((m*m,s.NV));c=np.zeros(m*m)
                    for vs,sg in sets:
                        # aggregate by variable
                        for v in np.unique(vs):
                            W=(vs==v)[A['lab']].astype(float); Cm=(Q.T@(W@Q)); Cm=(Cm+Cm.T).ravel()/2
                            if v==-1: c+=sg*Cm
                            else: C[:,v]+=sg*Cm
                    return cp.reshape(C@x+c,(m,m),order='C')
                if A['var'] is None: cons.append(mk([(varM2,1)])>>0)
                else:
                    cons.append(mk([(A['var'],1)])>>0); cons.append(mk([(varM2,1),(A['var'],-1)])>>0)
        obj=sum(s.w[t]*len(s.fib[t])*x[s.x[t]] for t in range(s.T))+sum(w_*X[s.U0+t] for t,(z,w_) in enumerate(s.nc))
        if extra: cons+=extra(s,x)
        pr=cp.Problem(cp.Minimize(obj),cons); t=time.time(); pr.solve(solver=cp.CLARABEL,verbose=verbose,**kw)
        s.xv=x.value; print('SDP',pr.status,pr.value,'constraints',len(L),'time',round(time.time()-t,1),[round(len(s.fib[t])*x.value[s.x[t]],3) for t in range(s.T)],[round(float(X.value[s.U0+t]),3) for t in range(len(s.nc))],flush=True)
        return pr.value
def load(fn,classes):
    sz=None;g=[]
    for l in open(fn):
        w=l.split()
        if w[0]=='sizes': sz=list(map(int,w[1:]))
        elif w[0]=='gen': g.append(np.array(list(map(int,w[1:]))))
        elif w[0]=='cls': break
    off=np.cumsum([0]+sz); idx=np.concatenate([np.arange(off[c],off[c+1]) for c in classes]); pos=np.full(off[-1],-1); pos[idx]=np.arange(len(idx))
    typ=np.concatenate([[k]*sz[c] for k,c in enumerate(classes)])
    return len(idx),[pos[h[idx]] for h in g],typ,pos,off
