"""Exact description of the third-moment relaxation for covers of G = U4(3).2_2 and U4(3).2_3.
Used by verify.py (exact check) and by make_cert.py (finds the certificates; not part of the proof).

Setting. G acts on its non-normal maximal subgroups ("members"), numbered as in rep.txt.  F is a set of members with
0/1 indicator x.  All statements are about averages E over G of functions of the translates gF.  Core classes: E[x_a],
E[x_a x_b], E[x_a x_b x_c] for core members a, b, c are the variables (one for each G-orbit of pairs / triples that is
used).  A class t that is not core has only the variable u_t = |F n class t|.  Points: 0 = "always 1" (border), 1..n = core members.
"""
import numpy as np, random, itertools as it
from fractions import Fraction as Fr
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

def load(fn):
    gens=[];cls=[]
    for l in open(fn):
        w=l.split()
        if w[0]=='sizes': sz=list(map(int,w[1:]))
        elif w[0]=='gen': gens.append(np.array(list(map(int,w[1:]))))
        elif w[0]=='cls':
            i=w.index(':'); cls.append((int(w[1]),w[4]=='true',any(x=='true' for x in w[5:i]),tuple(map(int,w[i+1:]))))
    return sz,gens,cls
def row_orbits(fn,inner=False):
    """fixed sets of the maximal cyclic subgroups outside the socle (inner=True: inside), one array per G-orbit"""
    sz,gens,cls=load(fn); N=sum(sz); seen=set(); out=[]; hv=np.random.default_rng(0).integers(0,2**62,N,dtype=np.int64)
    for o,mx,inN,fix in cls:
        if not mx or inN!=inner or o==1: continue
        s=tuple(sorted(fix))
        if s in seen: continue
        new=np.array([s]); allr={int(hv[new].sum()):s}; seen.add(s)
        while len(new):
            nx=[]
            for g in gens:
                im=np.sort(g[new],axis=1); h=hv[im].sum(1)
                for k,r in zip(h.tolist(),im):
                    if k not in allr: allr[k]=tuple(r.tolist()); nx.append(allr[k])
            new=np.array(nx,dtype=int).reshape(len(nx),len(s))
        rows=np.array(sorted(allr.values())); seen.update(map(tuple,rows.tolist())); out.append((o,rows))
    return out
def inv(a): b=np.empty_like(a); b[a]=np.arange(len(a)); return b
def comps(n,maps):
    r=np.concatenate([np.arange(n)]*len(maps)); c=np.concatenate(maps)
    k,l=connected_components(coo_matrix((np.ones(len(r),np.int8),(r,c)),shape=(n,n)),directed=False)
    f=np.full(k,n); np.minimum.at(f,l,np.arange(n)); o=np.argsort(f); rl=np.empty(k,int); rl[o]=np.arange(k)
    return k,rl[l],f[o]

class Model:
    def __init__(s,fn,core,nschreier=10,seed=7):
        sz,gens,_=load(fn); s.sz=sz; off=np.cumsum([0]+sz); s.off=off; s.core=core; s.nc=[t for t in range(len(sz)) if t not in core]
        s.gtyp=np.searchsorted(off,np.arange(off[-1]),side='right')-1
        idx=np.concatenate([np.arange(off[t],off[t+1]) for t in core]); s.glob=np.r_[-1,idx]; s.pos=np.zeros(off[-1],int); s.pos[idx]=np.arange(1,len(idx)+1)
        s.n=n=len(idx)+1; s.gens=G=[np.r_[0,s.pos[g[idx]]] for g in gens]; s.typ=np.r_[-1,s.gtyp[idx]]
        s.fib={t:np.where(s.typ==t)[0] for t in core}
        rnd=random.Random(seed); s.A={}; off3=0
        for t in core:
            q=int(s.fib[t][0]); T={q:np.arange(n)}; st=[q]           # T[p] = product of generators mapping q to p
            while st:
                p=st.pop()
                for g in G:
                    r=int(g[p])
                    if r not in T: T[r]=g[T[p]]; st.append(r)
            assert len(T)==sz[t]                                      # G is transitive on class t
            Ti={p:inv(h) for p,h in T.items()}; cur=np.arange(n); H=[]
            for _ in range(nschreier):
                for _ in range(8): cur=G[rnd.randrange(len(G))][cur]
                h=Ti[int(cur[q])][cur]; assert h[q]==q; H.append(h)   # elements of G fixing q
            I=np.arange(n*n); a,b=I//n,I%n
            k,lab,f=comps(n*n,[h[a]*n+h[b] for h in H]+[b*n+a])      # orbits of <H> on unordered pairs
            s.A[t]=dict(q=q,H=H,Ti=Ti,k=k,lab=lab.reshape(n,n),rep=[(int(x)//n,int(x)%n) for x in f],off=off3); off3+=k
        # variables: classes of labels (t,orbit) under "same G-orbit of sets {q,a,b}" (0 and repetitions dropped)
        par=np.arange(off3)
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for t in core:
            A=s.A[t]
            for o,(a,b) in enumerate(A['rep']):
                S=sorted({A['q'],a,b}-{0})
                for x in S:
                    B=s.A[s.typ[x]]; g=B['Ti'][x]; R=[int(g[z]) for z in S if z!=x]
                    for u,v in ([(R[0],R[1])] if len(R)==2 else [(0,R[0]),(R[0],R[0]),(B['q'],R[0])] if R else [(0,0),(0,B['q']),(B['q'],B['q'])]):
                        i,j=find(A['off']+o),find(B['off']+B['lab'][u,v])
                        if i!=j: par[j]=i
        root=np.array([find(x) for x in range(off3)]); u,ix=np.unique(root,return_inverse=True); s.NY=len(u)
        for t in core: A=s.A[t]; A['var']=ix[A['off']:A['off']+A['k']]; A['VM']=A['var'][A['lab']]     # VM[a,b] = variable of E[x_q x_a x_b]
        s.one=s.NY+len(s.nc)                                          # index of the constant 1
        s.W=s.one+1; s.u={t:s.NY+i for i,t in enumerate(s.nc)}
        V2=np.full((n,n),s.one)                                       # V2[a,b] = variable of E[x_a x_b]
        for t in core:
            A=s.A[t]; r0=A['VM'][0]
            for p in s.fib[t]: V2[p]=r0[A['Ti'][int(p)]]
        V2[0]=np.diag(V2); V2[0,0]=s.one; V2[:,0]=V2[0]; assert (V2==V2.T).all(); s.V2=V2
        s.x={t:int(V2[s.A[t]['q'],s.A[t]['q']]) for t in core}; s.hi=np.r_[np.ones(s.NY),[sz[t] for t in s.nc]]
    # ---- moments of products of at most three core members
    def mom(s,S):
        S=sorted(set(S)-{0})
        if not S: return s.one
        if len(S)<3: return int(s.V2[S[0],S[-1]])
        A=s.A[s.typ[S[0]]]; g=A['Ti'][S[0]]; return int(A['VM'][g[S[1]],g[S[2]]])
    def lit(s,lits,coef=1,extra=()):
        """coefficient vector of coef*E[prod of literals * x_extra], literal (p,1)=x_p, (p,0)=1-x_p"""
        v=np.zeros(s.W,object); pos=[p for p,e in lits if e]+list(extra); neg=[p for p,e in lits if not e]
        for r in range(len(neg)+1):
            for c in it.combinations(neg,r): v[s.mom(pos+list(c))]+=coef*(-1)**r
        return v
    # ---- valid inequalities (vector c with c.(y,u,1) >= 0), see PROOF.md
    def ineq_L(s,lits): return s.lit(lits)
    def ineq_R(s,t,row,i,mask,cnt):
        """sum over k in mask of E[phi_k (number of chosen core members of the row - 1)] + (non-core members of the row)"""
        q=s.A[t]['q']; v=np.zeros(s.W,object)
        for k,(e,f) in enumerate(PHI):
            if mask>>k&1:
                L=[(q,e),(i,f)]
                for j in row: v+=s.lit(L,1,(j,))
                v+=s.lit(L,-1)
        for c,m in cnt.items(): v[s.u[c]]+=Fr(m,s.sz[c])
        return v
    def ineq_C(s,t,i,k,cls,sign,c):
        """E[phi_k * sign*(number of chosen members of the classes cls - c)] >= 0"""
        A=s.A[t]; VM,V2,q=A['VM'],s.V2,A['q']; e,f=PHI[k]; J=np.concatenate([s.fib[z] for z in cls]); v=np.zeros(s.W,object)
        def add(M,a,co): 
            b=np.bincount(M[a,J],minlength=s.W)
            for z in np.nonzero(b)[0]: v[z]+=sign*co*int(b[z])
            v[M[a,a] if a else (M[0,0])]-=sign*co*c
        if i==0: add(VM,0,1) if e else (add(V2,0,1),add(VM,0,-1)); return v
        if e and f: add(VM,i,1)
        elif f: add(V2,i,1); add(VM,i,-1)
        elif e: add(VM,0,1); add(VM,i,-1)
        else: add(V2,0,1); add(V2,i,-1); add(VM,0,-1); add(VM,i,1)
        return v
    def ineq_S(s,t,e,w):
        """E[phi (w_0 + sum w_i x_i)^2] with phi = x_q (e=1) or 1-x_q (e=0); w integers"""
        A=s.A[t]; w=np.asarray(w,dtype=np.int64); nz=np.nonzero(w)[0]; assert len(nz)*int(np.abs(w).max())<2**31
        z=w[nz]; T=np.zeros(s.W,np.int64); np.add.at(T,A['VM'][np.ix_(nz,nz)].ravel(),np.outer(z,z).ravel())
        if not e: U=np.zeros(s.W,np.int64); np.add.at(U,s.V2[np.ix_(nz,nz)].ravel(),np.outer(z,z).ravel()); T=U-T
        return T.astype(object)
PHI=[(1,1),(0,1),(1,0),(0,0)]        # phi = (x_q or 1-x_q)(x_i or 1-x_i)
