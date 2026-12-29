"""Case distinctions and counting inequalities (exact).  Names refer to PROOF.md.
Classes of members (as in rep.txt):
 2_1: 0 lines (112), 1 a, 2 b = U4(2):2 (126), 3 A, 4 B = L3(4):2 (162), 5 points (280), 6 2xU3(3) (540), 7,8 (567), 9 (2835), 10,11 (4536)
 2_3: 0 lines (112), 1 A = L3(4) (162), 2 B = L3(4) (162), 3 points (280), 4 U3(3) (540), 5 (2835), 6,7,8 (4536), 9 (8505)
 2_2: 0 lines (112), 1 a = 2xU4(2) (126), 2 b = U4(2):2 (126), 3 points (280), 4 U3(3) (540), 5 2^4:S6 (567), 6 2^5:A6 (567), 7,8 S7 (1296), 9 (2835)"""
import numpy as np, collections, functools
from fractions import Fraction as Fr
from model import Model, row_orbits
SETUP={'2_1':dict(core=[0,1,2,3,4,5,6],rows=[0,1,3,5,6,7,8,10],pairs=[]),
       '2_3':dict(core=[0,1,2,4],rows=[1,3,4],pairs=[1,3,4]),
       '2_2':dict(core=[0,1,2,3,4,5,6],rows=[1,3,5,6,7,8],pairs=[1,3,5,6,8])}
def capacity(edges,x,y,same):
    """edges: weighted graph {(a,b):w}; same=True: largest total weight inside a set of at most x vertices;
    same=False: a on side 1, b on side 2, at most x and y vertices.  Subsets of each component, then knapsack (exact;
    for a two-sided component with more than 18 vertices the bound by the largest degrees on each side is used)."""
    adj=collections.defaultdict(dict); side={}
    for (a,b),w in edges.items():
        ka,kb=((a,0),(b,0)) if same else ((a,0),(b,1)); adj[ka][kb]=w; adj[kb][ka]=w
    left=set(adj); tabs=collections.Counter()
    while left:
        st=[min(left)]; comp=set(st)
        while st:
            v=st.pop()
            for z in adj[v]:
                if z not in comp: comp.add(z); st.append(z)
        left-=comp; V=sorted(comp,key=lambda z:(z[1],z[0])); m=len(V)
        n1=sum(1 for z in V if z[1]==0); ix={z:i for i,z in enumerate(V)}
        key=(m,n1,tuple(sorted((ix[p],ix[r],w) for p in V for r,w in adj[p].items() if ix[p]<ix[r])))
        tabs[key]+=1
    f=np.zeros((x+1,(0 if same else y)+1),dtype=np.int64)
    for key,mult in tabs.items():
        g=_table(key)
        for _ in range(mult):
            h=f.copy()
            for i in range(g.shape[0]):
                for j in range(g.shape[1]):
                    if (i or j) and g[i,j]>0 and i<=x and j<=(0 if same else y):
                        c=f[:f.shape[0]-i,:f.shape[1]-j]+g[i,j]; h[i:,j:]=np.maximum(h[i:,j:],c)
            f=h
    return int(f.max())
@functools.lru_cache(None)
def _table(key):
    m,n1,E=key
    if m>18:
        assert 0<n1<m; d=np.zeros(m,np.int64)
        for a,b,w in E: assert a<n1<=b; d[a]+=w; d[b]+=w
        s1=np.r_[0,np.cumsum(np.sort(d[:n1])[::-1])]; s2=np.r_[0,np.cumsum(np.sort(d[n1:])[::-1])]
        return np.minimum(s1[:,None],s2[None,:])
    W=np.zeros((m,m),np.int64)
    for a,b,w in E: W[a,b]=W[b,a]=w
    N=1<<m; e=np.zeros(N,np.int64); c1=np.zeros(N,np.int8); c2=np.zeros(N,np.int8)
    for v in range(m):                                  # e[S + v] = e[S] + weight(v,S), S < 2^v
        S=np.arange(1<<v); ws=np.zeros(1<<v,np.int64)
        for u in range(v): ws+=W[v,u]*(S>>u&1)
        e[1<<v:2<<v]=e[:1<<v]+ws; c1[1<<v:2<<v]=c1[:1<<v]+(v<n1); c2[1<<v:2<<v]=c2[:1<<v]+(v>=n1)
    g=np.zeros((n1+1,m-n1+1),np.int64)
    np.maximum.at(g,(c1,c2),e); return g
def max_collinear(y):
    """upper bound for the number of collinear pairs among y lines of H(3,9) (points of the generalised quadrangle Q-(5,3):
    cliques of size 4, no other triangles, a point off a clique is collinear with exactly one of its points)"""
    def noK4(y): return y*(y-1)//2 if y<4 else max(3+(y-3)+noK4(y-3),y*y//4)
    if y<4: return y*(y-1)//2
    return max(6+(y-4)+max_collinear(y-4),noK4(y))
class Setup:
    def __init__(s,name,fn,**kw):
        s.name=name; st=SETUP[name]; s.M=M=Model(fn,st['core'],**kw); s.orb=row_orbits(fn); s.rowids=st['rows']; s.pairs={}; s.fn=fn
        for r in s.rowids:                              # core parts and non-core counts
            R=s.orb[r][1]; ty=M.gtyp[R[0]]; cc=[i for i in range(len(ty)) if ty[i] in M.core]
            s.pairs[r]=dict(cols=cc,cnt={int(t):int((ty==t).sum()) for t in set(ty) if t not in M.core},N=len(R))
        s.rowset={}
        for r in st['pairs']:                           # graphs of the non-core members on the pairs (first two columns)
            R=s.orb[r][1]; ty=M.gtyp[R[0]]; p=s.pairs[r]; p['same']=bool(ty[0]==ty[1]); p['cl']=(int(ty[0]),int(ty[1])); p['graph']={}
            for t in p['cnt']:
                z=M.off[t]; p['graph'][t]=dict(collections.Counter(map(tuple,R[(R==z).any(1)][:,:2].tolist())))
    def has_row(s,r,core):
        """is there a row of orbit r with this core part (internal numbers)?"""
        if r not in s.rowset: s.rowset[r]=set(map(tuple,s.M.pos[s.orb[r][1][:,s.pairs[r]['cols']]].tolist()))
        return tuple(core) in s.rowset[r]
    @functools.lru_cache(None)
    def caps(s,r,x,y): p=s.pairs[r]; return {t:capacity(g,x,y,p['same']) for t,g in p['graph'].items()}
    def omitted(s,box,r):
        a,b=s.pairs[r]['cl']; sz=s.M.sz; return sz[a]-box.get(a,(0,0))[0], sz[b]-box.get(b,(0,0))[0]
    def uncovered(s,r,skip=None):
        """E[(1-x_a)(1-x_b)(1 - sum of the other core members)] for a row of orbit r with pair a,b"""
        M=s.M; R=M.pos[s.orb[r][1][0][s.pairs[r]['cols']]].tolist(); L=[(R[0],0),(R[1],0)]; v=M.lit(L)
        for j in R[2:]: v=v+M.lit(L,-1,(j,))
        return v
    def extra(s,job):
        """dict name -> exact inequality (vector) valid for the covers of this job"""
        M=s.M; box=job['box']; out={}
        for r,p in s.pairs.items():
            if 'graph' not in p: continue
            x,y=s.omitted(box,r); c=dict(s.caps(r,x,y)); v=-p['N']*s.unc(r); const=0
            if s.name=='2_3' and r==1 and x==18: assert s.distinct18(); c[5]=48; const=6
            for t,k in c.items(): v[M.u[t]]+=k
            v[M.one]+=const; out['X%d'%r]=v
        def lin(d,c):
            v=np.zeros(M.W,object)
            for t,k in d.items(): 
                if t in M.u: v[M.u[t]]+=Fr(k)
                else: v[M.x[t]]+=Fr(k)*M.sz[t]
            v[M.one]-=c; return v
        def zero(r,cl):   # E[prod over the members of the row in the first two columns and in class cl of (1-x)] = 0
            R=s.orb[r][1][0]; J=[int(M.pos[j]) for i,j in enumerate(R) if i<2 or M.gtyp[j] in cl]; return -M.lit([(j,0) for j in J])
        if s.name=='2_3':
            ylo=M.sz[0]-box.get(0,(0,112))[1]
            if ylo>=2:                                  # number of non-collinear omitted pairs of lines
                R=s.orb[4][1]; h=len(set(map(tuple,R[:,:2].tolist()))); a,b=M.pos[R[0][:2]].tolist(); v=h*M.lit([(a,0),(b,0)]); v[M.one]-=ylo*(ylo-1)//2-max_collinear(ylo); out['NC']=v
            if job.get('c5min'): out['c5']=lin({5:1},81)
            if job.get('BU'): out['BU']=lin({2:1,4:1},120)
        elif s.name=='2_2':
            m=job['mode']
            if '1' in m: out['m1']=zero(6,())
            if '2' in m: out['m2']=lin({5:1,7:1,8:1,9:1},27)
            if 'A' in m: out['mA']=zero(1,(3,))
            if 'B' in m: out['mB']=lin({4:Fr(1,6),5:Fr(1,18),6:Fr(1,54),7:Fr(1,18),8:Fr(1,18)},1)
            if 'u' in m: out['mu']=lin({4:1},6)
            if 'o' in m: out['mo']=lin({5:1,6:1,7:1,8:1},18)
            if 'C' in m: out['mC']=zero(8,())
            if 'D' in m: out['mD']=lin({6:1,7:1,8:1},6)
        return out
    @functools.lru_cache(None)
    def unc(s,r): return s.uncovered(r)
    @functools.lru_cache(None)
    def distinct18(s):
        d=collections.defaultdict(set); R=s.orb[1][1]; ty=s.M.gtyp[R[0]]
        for i in np.nonzero(ty==5)[0]:
            for r in R[:,[0,1,i]].tolist(): d[r[2]]|={r[0],r[1]}
        return len(d)==2835 and all(len(v)==18 for v in d.values()) and len(set(map(frozenset,d.values())))==2835
    def weights(s,job):
        w=np.zeros(s.M.W,object)
        for t in range(len(s.M.sz)):
            if t in s.M.u: w[s.M.u[t]]=Fr(1)
            elif t in s.M.x: w[s.M.x[t]]=Fr(s.M.sz[t])
        if job.get('c5min'): w[s.M.u[5]]=Fr(73,81)
        if s.name=='2_3': w[s.M.u[3]]=Fr(0)            # the points are counted separately
        return w
