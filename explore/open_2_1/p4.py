"""4-point SDP anchored at pairs. Points 0 border,1..n."""
import numpy as np, random, itertools as it, time, cvxpy as cp, pickle, warnings; warnings.filterwarnings('ignore')
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components
def inv(a): b=np.empty_like(a); b[a]=np.arange(len(a)); return b
def conn(n,maps):
    r=np.concatenate([np.arange(n)]*len(maps)); c=np.concatenate(maps)
    k,l=connected_components(coo_matrix((np.ones(len(r),np.int8),(r,c)),shape=(n,n)),directed=False)
    _,f=np.unique(l,return_index=True); return k,l,f
def trans(gens,q,N):
    T={q:np.arange(N)}; st=[q]
    while st:
        p=st.pop()
        for g in gens:
            r=int(g[p])
            if r not in T: T[r]=g[T[p]]; st.append(r)
    return T
def stab(gens,q,N,rnd,k=25):
    T=trans(gens,q,N); Ti={a:inv(x) for a,x in T.items()}; keys=sorted(T); S=[]
    # product replacement style random elements
    cur=np.arange(N)
    for _ in range(k):
        for _ in range(6): cur=gens[rnd.randrange(len(gens))][cur]
        h=Ti[int(cur[q])][cur]; assert h[q]==q; S.append(h)
    return S,Ti
class P4:
    def __init__(s,n,gens,typ,seed=1):
        s.N=N=n+1; rnd=random.Random(seed); s.gens=G=[np.concatenate([[0],g+1]) for g in gens]; s.typ=np.r_[-1,typ]; nt=max(typ)+1
        s.fib=[np.where(s.typ==t)[0] for t in range(nt)]
        s.rep1=[int(F[0]) for F in s.fib]; s.to1={}  # x -> perm mapping x to rep1
        s.pairs=[]; s.sub=[]  # per type: suborbit label, perm mapping y to suborbit rep
        for t in range(nt):
            S,Ti=stab(G,s.rep1[t],N,rnd); s.to1.update(Ti)
            k,l,f=conn(N,S); lab=np.full(N,-1); T2={}
            for z in f:
                z=int(z)
                if z==0 or z==s.rep1[t]: continue
                S2,Ti2=stab(S,z,N,rnd); lab[l==l[z]]=len(s.pairs); T2.update(Ti2)
                s.pairs.append(dict(t=t,a=s.rep1[t],b=z,H=S2,size=int((l==l[z]).sum())))
            s.sub.append((lab,T2))
        # unify pair types by swap: keep one of (a,b),(b,a)
        def canon(x,y):
            t=s.typ[x]; g=s.to1[x]; y1=int(g[y]); lab,T2=s.sub[t]; return lab[y1],T2[y1],g
        s.canon=canon
        keep={}
        for i,p in enumerate(s.pairs):
            j=canon(p['b'],p['a'])[0]; p['swap']=int(j)
        s.act=[i for i,p in enumerate(s.pairs) if p['swap']>=i]
        off=0
        for i in s.act:
            p=s.pairs[i]; I=np.arange(N*N); x,y=I//N,I%N
            maps=[h[x]*N+h[y] for h in p['H'][:12]]+[y*N+x]
            if p['swap']==i:
                j,g2,g1=canon(p['b'],p['a']); h=g2[g1]; assert h[p['b']]==p['a'] and h[p['a']]==p['b']; p['sw']=h
            k,l,f=conn(N*N,maps); p['k']=k; p['lab']=l.reshape(N,N); p['rep']=[(int(z)//N,int(z)%N) for z in f]; p['off']=off; off+=k
            print('pair',i,'types',p['t'],s.typ[p['b']],'suborbit',p['size'],'swap->',p['swap'],'orbitals',k,flush=True)
        s.off=off
        par=np.arange(off)
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        cache={}
        def lookup(x,y,u,v): # label of (x,y|u,v)
            j,g2,g1=canon(x,y)
            if j not in s.act: 
                j,g2,g1=canon(y,x)
            u,v=int(g2[g1[u]]),int(g2[g1[v]]); p=s.pairs[j]; return p['off']+p['lab'][u,v]
        s.lookup=lookup
        setkey=np.zeros(off,int)
        low={}  # lower-order: key canonical
        for i in s.act:
            p=s.pairs[i];a,b=p['a'],p['b']
            for o,(c,d) in enumerate(p['rep']):
                S=sorted({a,b,c,d}-{0}); me=p['off']+o
                # all ways: ordered pair (x,y) from S, remaining set must be represented by (u,v) incl. repeats
                for x,y in it.permutations(S,2):
                    R=[z for z in S if z not in (x,y)]
                    cand=[(R[0],R[1])] if len(R)==2 else ([(R[0],R[0]),(0,R[0]),(x,R[0])] if len(R)==1 else [(0,0),(x,y)])
                    for u,v in cand:
                        w=lookup(x,y,u,v); r1,r2=find(me),find(w)
                        if r1!=r2: par[r1]=r2
        root=np.array([find(x) for x in range(off)]); u,idx=np.unique(root,return_inverse=True)
        s.NV=len(u)+nt; s.var=idx+nt     # vars 0..nt-1 : x_t ; pair moments etc
        # second moment lookup: E[x_a x_b]
        for i in s.act:
            p=s.pairs[i]; p['V']=s.var[p['off']:p['off']+p['k']]; p['VM']=p['V'][p['lab']]
        s.order={}
        # V2 matrix (var ids), V2[0,0]=-1 const
        V2=np.full((N,N),-1); 
        for x in range(1,N): V2[0,x]=V2[x,0]=V2[x,x]=s.typ[x]
        pv={i:s.pairs[i]['VM'][0,0] for i in s.act}
        for t in range(nt):
            lab,_=s.sub[t]
            for x in s.fib[t]:
                g=s.to1[int(x)]; l=lab[g]; 
                for y in range(1,N):
                    if y==x: continue
                    j=l[y]; j=j if j in pv else s.pairs[j]['swap']; V2[x,y]=pv[j]
        assert (V2==V2.T).all(); s.V2=V2
        # E[x_a x_c x_d]-matrix for a in pair: VM_a[c,d]; use lookup by representatives of K-orbitals
        s.V3={}
        for i in s.act:
            p=s.pairs[i]
            for nm,q in (('A',p['a']),('B',p['b'])):
                v=np.zeros(p['k'],int)
                for o,(c,d) in enumerate(p['rep']):
                    S=sorted({q,c,d}-{0})
                    v[o]=s.v3(S)
                p[nm]=v
            p['M2']=np.array([V2[c,d] for c,d in p['rep']])
        print('variables',s.NV,flush=True)
    def v3(s,S):
        if len(S)==1: return s.typ[S[0]]
        if len(S)==2: return s.V2[S[0],S[1]]
        a,b,c=S; return s.var[s.lookup(a,b,0,c)]
if __name__=='__main__':
    from ksdp import readK
    g=readK('G.txt')[0]['gens']; P=P4(820,g,np.r_[np.zeros(280,int),np.ones(540,int)])
