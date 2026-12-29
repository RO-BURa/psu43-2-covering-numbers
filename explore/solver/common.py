"""All rows (fixed sets of maximal cyclic subgroups outside N) for exploration.
usage: python3 code/common.py data/2_1/rep.txt rows.pkl"""
import numpy as np, pickle, time, sys
from math import gcd
phi=lambda n:sum(1 for k in range(1,n+1) if gcd(k,n)==1)
def load(fn):
    gens=[];cls=[]
    for l in open(fn):
        w=l.split()
        if w[0]=='sizes': sz=list(map(int,w[1:]))
        elif w[0]=='names': names=w[1:]
        elif w[0]=='normal': normal=list(map(int,w[1:]))
        elif w[0]=='order': order=int(w[1])
        elif w[0]=='gen': gens.append(np.array(list(map(int,w[1:]))))
        elif w[0]=='cls':
            i=w.index(':')
            cls.append(dict(o=int(w[1]),n=int(w[2]),cen=int(w[3]),mx=w[4]=='true',inN=[x=='true' for x in w[5:i]],fix=np.array(list(map(int,w[i+1:])),dtype=int)))
    off=np.cumsum([0]+sz); typ=np.searchsorted(off,np.arange(off[-1]),side='right')-1
    for c in cls: c['prof']=np.bincount(typ[c['fix']],minlength=len(sz))
    return dict(sz=sz,names=names,normal=normal,order=order,gens=gens,cls=cls,off=off,typ=typ)
def orbit(s,gens):
    seen={s};st=[s]
    while st:
        t=st.pop()
        for g in gens:
            u=tuple(sorted(g[list(t)].tolist()))
            if u not in seen: seen.add(u);st.append(u)
    return sorted(seen)
def outer_rows(D):
    """fixed sets of all maximal cyclic subgroups outside the normal subgroup(s)"""
    cyc={}
    for c in D['cls']:
        if c['mx'] and not any(c['inN']) and c['o']>1:
            k=tuple(c['fix']); cyc.setdefault(k,dict(o=c['o'],n=0))['n']+=c['n']
    R=[]
    for k,v in cyc.items():
        r=orbit(k,D['gens']); R.append(dict(o=v['o'],rows=np.array(r,dtype=np.int32),nsub=v['n']//phi(v['o'])))
    return R
if __name__=='__main__':
    D=load(sys.argv[1]); t=time.time(); R=outer_rows(D)
    for r in R: print(r['o'],len(r['rows']),r['nsub'],np.bincount(D['typ'][r['rows'][0]],minlength=len(D['sz'])))
    pickle.dump(dict(sz=D['sz'],names=D['names'],off=D['off'],R=R),open(sys.argv[2],'wb')); print(time.time()-t)
