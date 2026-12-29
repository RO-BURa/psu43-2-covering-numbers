"""Exact construction of the symmetric relaxation of the covering problem for G = U4(3).2_x.
Shared by solve.py (floating point, finds a certificate) and verify.py (exact check).
Data: data/2_x/rep.txt from export.g (G acting on its non-normal maximal subgroups).
Environment: CORE = core classes (comma separated, default 0..6); INNER=1 uses all rows (case N not in F),
otherwise only the rows of maximal cyclic subgroups outside N; ROWIDX (exploration only) keeps a subset of row classes.
extra_cuts (exploration only, see explore/) adds local inequalities; the certificates in data/ use none."""
import numpy as np
from fractions import Fraction as Fr
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import os
CORE=[int(x) for x in os.environ.get('CORE','0,1,2,3,4,5,6').split(',')]
def load(fn):
    gens=[];cls=[]
    for l in open(fn):
        w=l.split()
        if w[0]=='sizes': sz=list(map(int,w[1:]))
        elif w[0]=='names': names=w[1:]
        elif w[0]=='gen': gens.append(np.array(list(map(int,w[1:]))))
        elif w[0]=='cls':
            i=w.index(':')
            cls.append(dict(o=int(w[1]),n=int(w[2]),mx=w[4]=='true' and (os.environ.get('INNER')=='1' or not any(x=='true' for x in w[5:i])) and int(w[1])>1,fix=np.array(list(map(int,w[i+1:])),dtype=int)))
    return sz,names,gens,cls
class Model:
    def __init__(self,fn):
        sz,names,gens,cls=load(fn); self.sz,self.names,self.cls=sz,names,cls
        global NONCORE; NONCORE=[t for t in range(len(sz)) if t not in CORE]
        off=np.cumsum([0]+sz); self.off=off; Nall=off[-1]
        self.typ=typ=np.searchsorted(off,np.arange(Nall),side='right')-1
        # core points 1..n ; point 0 = extra fixed point (border of the moment matrix)
        idx=np.concatenate([np.arange(off[t],off[t+1]) for t in CORE]); n=len(idx)+1
        pos=-np.ones(Nall,int); pos[idx]=np.arange(1,n)
        g2=[np.concatenate([[0],pos[g[idx]]]) for g in gens]; assert all((h>0)[1:].all() for h in g2)
        ctyp=np.concatenate([[-1],typ[idx]])
        I=np.arange(n*n); i,j=I//n,I%n
        r=np.concatenate([I]*len(g2)); c=np.concatenate([g[i]*n+g[j] for g in g2])
        k,lab=connected_components(coo_matrix((np.ones(len(r),np.int8),(r,c)),shape=(n*n,n*n)),directed=False)
        lab=lab.reshape(n,n)
        # relabel orbitals canonically by first occurrence in row-major order
        _,first=np.unique(lab,return_index=True); order=np.argsort(first); rl=np.empty(k,int); rl[order]=np.arange(k); lab=rl[lab]
        self.n,self.pos,self.ctyp,self.lab,self.K=n,pos,ctyp,lab,k
        self.size=np.bincount(lab.ravel(),minlength=k)                  # number of pairs in each orbital
        self.rep=[tuple(np.argwhere(lab==o)[0]) for o in range(k)]
        self.tr=np.array([lab[b,a] for a,b in self.rep])                  # transpose orbital
        self.fib={t:np.where(ctyp==t)[0] for t in [-1]+CORE}
        # variables: y_s for symmetric core orbitals s (pairs of core points), u_t for noncore classes
        core_orbs=[o for o in range(k) if ctyp[self.rep[o][0]]>=0 and ctyp[self.rep[o][1]]>=0]
        sym=sorted(set(min(o,self.tr[o]) for o in core_orbs))
        self.yid={s:i for i,s in enumerate(sym)}; self.NY=len(sym)
        self.svar=np.full(k,-1)
        for o in core_orbs: self.svar[o]=self.yid[min(o,self.tr[o])]
        self.uid={t:self.NY+i for i,t in enumerate(NONCORE)}; self.NV=self.NY+len(NONCORE)
        self.xvar={t:self.svar[self.lab[self.fib[t][0],self.fib[t][0]]] for t in CORE}
        self.ext_border={t:(self.lab[0,self.fib[t][0]],self.lab[self.fib[t][0],0]) for t in CORE}
        self.o00=self.lab[0,0]
        self.gens=gens
    def orbit_sets(self,fix):
        s=tuple(sorted(fix.tolist())); seen={s}; st=[s]
        while st:
            t=st.pop()
            for g in self.gens:
                u=tuple(sorted(g[list(t)].tolist()))
                if u not in seen: seen.add(u); st.append(u)
        return sorted(seen)
    def c9_local(self):
        """for the point q = first member of class 5: for each of the two classes of C9 rows, the rows through q
        (as tuples of global indices) and their members."""
        q=self.off[5]; out={}
        for (order,fix) in self.rows():
            if order!=9: continue
            prof=np.bincount(self.typ[fix],minlength=len(self.sz))
            cl=1 if prof[1]>0 else 2
            R=[r for r in self.orbit_sets(fix) if q in r]
            out[cl]=R
        return q,out
    # ---------- linear constraints: dict var->Fraction, const Fraction, meaning sum + const >= 0
    def rows(self):
        """one representative fixed set per conjugacy class of maximal cyclic subgroups"""
        seen=set();out=[]
        for c in self.cls:
            if c['mx'] and tuple(c['fix']) not in seen: seen.add(tuple(c['fix'])); out.append((c['o'],c['fix']))
        if os.environ.get('ROWIDX'): out=[out[int(k)] for k in os.environ['ROWIDX'].split(',')]
        return out
    def constraints(self,cuts=False):
        L=[];names=[]
        X=self.xvar; sz=self.sz
        def add(d,c,nm):
            d={k:Fr(v) for k,v in d.items() if v!=0}; L.append((d,Fr(c))); names.append(nm)
        for t in CORE: add({X[t]:-1},1,'x<=1 %d'%t)
        for t in NONCORE: add({self.uid[t]:1},0,'u>=0 %d'%t); add({self.uid[t]:-1},sz[t],'u<=size %d'%t)
        for s,v in self.yid.items():
            a,b=self.rep[s]; ta,tb=self.ctyp[a],self.ctyp[b]
            add({v:1},0,'y>=0')
            if v in X.values(): continue
            add({X[ta]:1,v:-1} if ta!=tb else {X[ta]:1,v:-1},0,'y<=x')
            if ta!=tb: add({X[tb]:1,v:-1},0,'y<=x')
            d={v:1}; d[X[ta]]=d.get(X[ta],0)-1; d[X[tb]]=d.get(X[tb],0)-1; add(d,1,'y>=x+x-1')
        for (order,fix) in self.rows():
            Rc=self.pos[fix[self.pos[fix]>0]]; Rn=fix[self.pos[fix]<0]
            nc={self.uid[t]:Fr(int((self.typ[Rn]==t).sum()),sz[t]) for t in NONCORE if (self.typ[Rn]==t).any()}
            Sc={}
            for j in Rc: Sc[X[self.ctyp[j]]]=Sc.get(X[self.ctyp[j]],0)+1
            d=dict(Sc); d.update(nc); add(d,-1,'row%d'%order)
            seen=set()
            for i in range(1,self.n):
                key=(self.ctyp[i],tuple(sorted(self.svar[self.lab[i,Rc]])))
                if key in seen: continue
                seen.add(key)
                sy={}
                for o in self.lab[i,Rc]: sy[self.svar[o]]=sy.get(self.svar[o],0)+1
                if i not in Rc:    # x_i (S-1) >= 0
                    d=dict(sy); d.update(nc); d[X[self.ctyp[i]]]=d.get(X[self.ctyp[i]],0)-1; add(d,0,'x*row%d'%order)
                # (1-x_i)(S-1) >= 0, using x_i*x_j <= ... dropped (>=0) for noncore j: S - 1 - sum_core y - (dropped) + x_i
                d=dict(Sc); d.update(nc)
                for k2,v in sy.items(): d[k2]=d.get(k2,0)-v
                d[X[self.ctyp[i]]]=d.get(X[self.ctyp[i]],0)+1; add(d,-1,'(1-x)*row%d'%order)
        if cuts:
            # point cut: x_q + 2/5*(chosen lines through q) + 1/10*(chosen U4(2) of class cl over q) >= 1 for every point q,
            # averaged over G (a point lies on 4 lines, a line has 10 points; a point lies under 18 U4(2) of each class,
            # each U4(2) lies over 40 points), and multiplied by x_i and by 1-x_i for every core member i.
            q,loc=self.c9_local(); qq=self.pos[q]
            for cl in [1,2]:
                lines=sorted(set(j for r in loc[cl] for j in r if self.typ[j]==0)); us=sorted(set(j for r in loc[cl] for j in r if self.typ[j]==cl))
                assert len(lines)==4 and len(us)==18
                nb0=self.pos[np.array(lines)]; nb1=self.pos[np.array(us)]
                e={X[5]:Fr(1),X[0]:Fr(2,5)*4,X[cl]:Fr(1,10)*18}; add(e,-1,'cut %d'%cl)
                seen=set()
                for i in range(1,self.n):
                    key=(self.ctyp[i],self.svar[self.lab[i,qq]],tuple(sorted(self.svar[self.lab[i,nb0]])),tuple(sorted(self.svar[self.lab[i,nb1]])))
                    if key in seen: continue
                    seen.add(key)
                    d={}
                    def ad(k2,v): d[k2]=d.get(k2,0)+v
                    ad(self.svar[self.lab[i,qq]],1)
                    for o in self.lab[i,nb0]: ad(self.svar[o],Fr(2,5))
                    for o in self.lab[i,nb1]: ad(self.svar[o],Fr(1,10))
                    f=dict(d); f[X[self.ctyp[i]]]=f.get(X[self.ctyp[i]],0)-1; add(f,0,'x*cut %d'%cl)
                    g=dict(e)
                    for k2,v in d.items(): g[k2]=g.get(k2,0)-v
                    g[X[self.ctyp[i]]]=g.get(X[self.ctyp[i]],0)+1; add(g,-1,'(1-x)*cut %d'%cl)
        for (q,nbw) in getattr(self,'extra_cuts',[]):
            # cut: chi_q + sum_j w_j chi_j >= 1 for every cover (q a core member); averaged, and times chi_i, (1-chi_i)
            qq=self.pos[q]; assert qq>0
            core=[(self.pos[j],w) for j,w in nbw if self.pos[j]>0]; non=[(j,w) for j,w in nbw if self.pos[j]<0]
            ncd={}
            for j,w in non: ncd[self.uid[self.typ[j]]]=ncd.get(self.uid[self.typ[j]],0)+Fr(w)/self.sz[self.typ[j]]
            e={X[self.ctyp[qq]]:Fr(1)}
            for j,w in core: e[X[self.ctyp[j]]]=e.get(X[self.ctyp[j]],0)+Fr(w)
            for k2,v in ncd.items(): e[k2]=e.get(k2,0)+v
            add(e,-1,'cut')
            cj=np.array([j for j,_ in core]); cw=[Fr(w) for _,w in core]
            seen=set()
            for i in range(1,self.n):
                key=(self.ctyp[i],self.svar[self.lab[i,qq]],tuple(sorted(zip(self.svar[self.lab[i,cj]].tolist(),[str(w) for w in cw]))))
                if key in seen: continue
                seen.add(key)
                d={}
                def ad(k2,v): d[k2]=d.get(k2,0)+v
                ad(self.svar[self.lab[i,qq]],Fr(1))
                for o,w in zip(self.lab[i,cj],cw): ad(self.svar[o],w)
                f=dict(d)
                for k2,v in ncd.items(): f[k2]=f.get(k2,0)+v
                f[X[self.ctyp[i]]]=f.get(X[self.ctyp[i]],0)-1; add(f,0,'x*cut')
                g=dict(e)
                for k2,v in d.items(): g[k2]=g.get(k2,0)-v
                g[X[self.ctyp[i]]]=g.get(X[self.ctyp[i]],0)+1; add(g,-1,'(1-x)*cut')
        return L,names
    def objective(self):
        d={self.xvar[t]:Fr(self.sz[t]) for t in CORE}
        for t in NONCORE: d[self.uid[t]]=Fr(1)
        return d
    # moment matrix M(z) = E00 + sum_o y_svar(o) A_o + sum_t x_t (A_(0,t)+A_(t,0)) ; return coefficient of each var in <Z,M> given zeta (Z=sum zeta_c A_c)
    def pair_with(self,zeta):
        """<Z,M(z)> = const + sum_v coef[v] z_v, Z given by coefficients zeta over all orbitals (exact or float)"""
        coef=[0]*self.NV; const=zeta[self.o00]*int(self.size[self.o00])
        for o in range(self.K):
            if self.svar[o]>=0: coef[self.svar[o]]+=zeta[o]*int(self.size[o])
        for t in CORE:
            a,b=self.ext_border[t]; coef[self.xvar[t]]+=zeta[a]*int(self.size[a])+zeta[b]*int(self.size[b])
        return const,coef
    def structure_constants(self):
        """p[a,b,c] = #{j: (i,j) in a, (j,k) in b} for (i,k) in c"""
        K=self.K; p=np.zeros((K,K,K),dtype=np.int64)
        for c in range(K):
            i,k=self.rep[c]; np.add.at(p[:,:,c],(self.lab[i,:],self.lab[:,k]),1)
        return p
