import sys,pickle,warnings; warnings.filterwarnings('ignore'); from sdp3 import *
D=pickle.load(open('rows1.pkl','rb')); n,g,typ,pos,off=load('/tmp/a/psu43-2-covering-numbers/data/2_1/rep.txt',[0,1,2])
R=[r['rows'] for r in D['R'] if r['o']==10][0]; H=np.unique(R[:,:4],axis=0)
P=P3(n,g,typ,[1,1,1],[pos[H]],[0,1,2])
def fixcount(classes,val):
    """sum over classes = val exactly, multiplied by every monomial x_a x_b through anchors"""
    def ex(s,x):
        J=np.concatenate([s.fib[t] for t in classes]); cons=[]; rows=set()
        for A in s.A:
            for (a,b) in A['rep']:
                pass
            # sum_j T(q,a,j) = val*T(q,a)
            seen=set()
            for a in range(s.n):
                c=np.bincount(A['VM'][a,J],minlength=s.NV).astype(float); c[A['VM'][0,a] if a else A['VM'][0,0]]-=val
                k=tuple(c); 
                if k in rows: continue
                rows.add(k)
                cons.append(c)
        c=np.zeros(s.NV)
        for t in classes: c[s.x[t]]=len(s.fib[t])
        M=np.array(cons); return [M@x==0, c@x==val]
    return ex
if __name__=='__main__':
    for u in range(1,32):
        print('u',u,end=' '); v=P.solve(extra=fixcount([0],112-u)); print('  -> need',v,'target 108')
