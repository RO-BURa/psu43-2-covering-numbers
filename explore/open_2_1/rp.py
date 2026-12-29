"""row-pair products"""
from sdp3 import *
def row_action(srt,h,key): return np.array([key[tuple(x)] for x in np.sort(h[srt],axis=1).tolist()])
def rowpairs(s,Rs):
    """list of coefficient vectors (dict,const): phi*(t_r-1)(t_s-1)>=0, phi in {1,xq,1-xq}; same row: phi*(t-1)(t-2)>=0"""
    out=[];seen=set(); N=s.n
    srt=np.concatenate([[1]]) 
    R=[np.sort(np.array(r)+1,axis=1) for r in Rs]
    allr=[tuple(x) for r in R for x in r.tolist()]; key={x:i for i,x in enumerate(allr)}; m=len(allr)
    for A in s.A:
        acts=[np.array([key[tuple(sorted(h[list(x)].tolist()))] for x in allr]) for h in A['H'][:12]]
        k,lab,f=orbitals(m,acts); VM=A['VM'];V2=s.V2;D=np.diag(V2);q=A['q']
        for z in f:
            i,j=int(z//m),int(z%m)
            if i>j: continue
            a=np.array(allr[i]);b=np.array(allr[j])
            def vec(quad,l1,l2,c,lin1=None):
                v=np.zeros(s.NV+1); np.add.at(v,quad.ravel(),1.0); return v
            Q3=VM[np.ix_(a,b)].ravel(); Q2=V2[np.ix_(a,b)].ravel()
            La3=VM[0,a];Lb3=VM[0,b];La2=D[a];Lb2=D[b]
            def mk(Q,La,Lb,one):
                v=np.zeros(s.NV+1)
                np.add.at(v,Q,1.0)
                if i!=j: np.add.at(v,La,-1.0);np.add.at(v,Lb,-1.0); v[one]+=1
                else: np.add.at(v,La,-3.0); v[one]+=2
                return v
            v3=mk(Q3,La3,Lb3,D[q]); v2=mk(Q2,La2,Lb2,s.NV)
            for v in (v3,v2-v3):
                t=tuple(v)
                if t in seen: continue
                seen.add(t); out.append(v)
        print('row pairs orbits',k,'->',len(out),flush=True)
    return np.array(out)
