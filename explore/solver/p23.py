import sys,pickle,warnings; warnings.filterwarnings('ignore'); from sdp3 import *
from tau2a import fixcount
FN3='/tmp/a/psu43-2-covering-numbers/data/2_3/rep.txt'
def setup(rowsfile,FN,core,sel,anchors,free=(),drop=(),cost=None):
    """core classes; sel: indices of row classes; drop: classes known empty/ignored(members removed)"""
    D=pickle.load(open(rowsfile,'rb')); sz=D['sz']; ncl=[t for t in range(len(sz)) if t not in core and t not in drop]
    n,g,typ,pos,off=load(FN,core); allt=np.searchsorted(off,np.arange(off[-1]),side='right')-1
    rows=[];ncr=[]
    for k in sel:
        R=D['R'][k]['rows']; p=allt[R[0]]; ci=[i for i in range(len(p)) if p[i] in core]
        U=np.unique(pos[R[:,ci]],axis=0); rows.append(U); ncr.append({ncl.index(t):int((p==t).sum()) for t in ncl if (p==t).any()})
        print('rows',D['R'][k]['o'],U.shape,{ncl[t]:c for t,c in ncr[-1].items()},flush=True)
    return P3(n,g,typ,[1]*len(core),rows,anchors,nc=[(sz[t],1) for t in ncl],ncrows=ncr)
if __name__=='__main__':
    t=time.time()
    P=setup('rows3.pkl',FN3,[0,1,2],[1,3,4],[0,1,2]); print(time.time()-t); P.solve(); print(time.time()-t)
    pickle.dump(P,open('P23.pkl','wb'))
    for a in (161,155,150,140): print('A',a); P.solve(extra=fixcount([1],a))
