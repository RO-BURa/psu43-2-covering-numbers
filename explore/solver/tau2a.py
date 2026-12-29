import sys,pickle,warnings; warnings.filterwarnings('ignore'); from sdp3 import *
def fixcount(classes,val):
    def ex(s,x):
        J=np.concatenate([s.fib[t] for t in classes]); cons=[]; rows=set()
        for A in s.A:
            for a in range(s.n):
                c=np.bincount(A['VM'][a,J],minlength=s.NV).astype(float); c[A['VM'][0,a] if a else A['VM'][0,0]]-=val
                k=tuple(c)
                if k in rows: continue
                rows.add(k); cons.append(c)
        c=np.zeros(s.NV)
        for t in classes: c[s.x[t]]=len(s.fib[t])
        return [np.array(cons)@x==0, c@x==val]
    return ex
D=pickle.load(open('rows1.pkl','rb')); FN='/tmp/a/psu43-2-covering-numbers/data/2_1/rep.txt'
if __name__=='__main__':
    n,g,typ,pos,off=load(FN,[5,6]); R=D['R'][8]['rows']
    P=P3(n,g,typ,[1,1],[pos[R[:,:11]]],[0,1],nc=[(2835,1)],ncrows=[{0:9}])
    P.solve()
    for m in [0,30,54,70,85,100,120,140]: print('m',m); P.solve(extra=fixcount([1],m))
