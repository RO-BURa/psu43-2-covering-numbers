"""Reading and writing of certificates.  One block per case:
job {json}          the case: T, box (bounds for the number of chosen members of a class), mode, ...
l X name            multiplier l (over 2^80) and the inequality it belongs to, see cases.py / model.py
l L p,e p,e [p,e]   literal product;  l R t r i mask m1 m2 ..  row inequality;  l C t i k T | lo c | hi c  count inequality
l S t e p x:v ..    square: the integer vector w has value v on the points x' with (p,x') in the same H-orbit as (p,x)"""
import json, numpy as np, gzip
def enc_S(M,d):
    _,t,e,w=d; w=np.array(w); lab=M.A[t]['lab']; order=np.argsort([M.sz[t_]*0+0 for t_ in [0]])
    dg=np.diag(lab); size=np.bincount(dg); cand=sorted({int(np.where(dg==o)[0][0]) for o in range(len(size)) if size[o]},key=lambda p:size[dg[p]]) if not hasattr(M,'_cand%d'%t) else getattr(M,'_cand%d'%t)
    setattr(M,'_cand%d'%t,cand)
    for p in cand:
        for p in M_orbit(M,t,p):
            l=lab[p]; mx=np.full(l.max()+1,-2**62); mx[l]=w
            if (mx[l]==w).all():
                u,f=np.unique(l,return_index=True); return 'S %d %d %d '%(t,e,p)+' '.join('%d:%d'%(x,w[x]) for x in f if w[x])
    return 'S %d %d -1 '%(t,e)+' '.join('%d:%d'%(x,w[x]) for x in np.nonzero(w)[0])
def M_orbit(M,t,p):
    dg=np.diag(M.A[t]['lab']); return np.where(dg==dg[p])[0][:400].tolist()
def dec_S(M,f):
    t,e,p=int(f[0]),int(f[1]),int(f[2]); w=np.zeros(M.n,np.int64); L=None if p<0 else M.A[t]['lab'][p]
    if p<0:
        for z in f[3:]: x,v=z.split(':'); w[int(x)]=int(v)
    else:
        tab=np.zeros(M.A[t]['k'],np.int64)
        for z in f[3:]: x,v=z.split(':'); tab[L[int(x)]]=int(v)
        w=tab[L]
    return ('S',t,e,w)
def dump(M,d):
    if d[0]=='S': return enc_S(M,d)
    if d[0]=='X': return 'X '+d[1]
    if d[0]=='L': return 'L '+' '.join('%d,%d'%z for z in d[1])
    if d[0]=='R': return 'R %d %d %d %d '%(d[1],d[2],d[4],d[5])+' '.join(map(str,d[3]))
    if d[0]=='C': return 'C %d %d %d '%d[1:4]+' '.join(map(str,d[4]))
def parse(M,f):
    k=f[0]; f=f[1:]
    if k=='S': return dec_S(M,f)
    if k=='X': return ('X',f[0])
    if k=='L': return ('L',tuple(tuple(map(int,z.split(','))) for z in f))
    if k=='R': a=list(map(int,f)); return ('R',a[0],a[1],tuple(a[4:]),a[2],a[3])
    if k=='C': return ('C',int(f[0]),int(f[1]),int(f[2]),(f[3],)+tuple(map(int,f[4:])))
    raise ValueError(k)
def write(fn,M,certs):
    with gzip.open(fn,'wt') as o:
        for job,cert in certs:
            j=dict(job); j['box']={str(t):list(b) for t,b in job['box'].items()}; o.write('job '+json.dumps(j,sort_keys=True)+'\n')
            for l,d in cert:
                if l>0: o.write('%d %s\n'%(l,dump(M,d)))
def read(fn):
    cur=None
    for line in gzip.open(fn,'rt'):
        w=line.split()
        if w[0]=='job':
            if cur: yield cur
            j=json.loads(line[4:]); j['box']={int(t):tuple(b) for t,b in j['box'].items()}; cur=(j,[])
        else: cur[1].append(w)
    if cur: yield cur
