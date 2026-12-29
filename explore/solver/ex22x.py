from bb import *
from math import comb
NCL=[7,8,9]; Ns=(181440,102060,68040,136080,163296)
def capf(y,xa,xb):
    fc=min(int(y*(2+y/4)/2+1e-9),comb(y,2))
    return ({7:6*min(70,y-(-(-y//11)),fc),8:6*min(70,y-(-(-y//11)),fc)},
     {9:36 if xb>=2 else 0}, {9:24 if xa>=2 else 0},
     {7:min(105,3*y,xb),8:min(105,3*y,xb),9:min(48,3*y,4*xb)}, {7:6*min(21,xa,xb),8:6*min(21,xa,xb)})
def make(P,mode):
    mv=mover(P); P.move=lambda A,x,y: mv(A,x,y); rows=[]; NV=P.NV
    for i,N in zip((0,1,2,3,5),Ns): r=P.rows[i][0]; rows.append(N*phirow(P,r[0],r[1],r[2:]))
    r=P.rows[3][0]; inc=phirow(P,r[0],r[1],[]); r=P.rows[0][0]; assert P.typ[r[2]]==3; llp=phirow(P,r[0],r[1],[r[2]]); r=P.rows[5][0]; abp=phirow(P,r[0],r[1],[]); P.move=None
    def extra(s,box):
        y=112-box.get(0,(0,112))[0]; xa=126-box.get(1,(0,126))[0]; xb=126-box.get(2,(0,126))[0]; out=[]
        for v,cap,N in zip(rows,capf(y,xa,xb),Ns):
            w=np.zeros(NV+4); w[:NV]=-v[:-1]; w[-1]=-v[-1]
            for t,c in cap.items(): w[NV+NCL.index(t)]=c
            out.append(w/N*10)
        def eq(v): w=np.zeros(NV+4); w[:NV]=-v[:-1]; w[-1]=-v[-1]; out.append(w)
        def nn(d,u={}): 
            w=np.zeros(NV+4); w[-1]=-1
            for t,c in u.items(): w[P.x[t]]=c*len(P.fib[t])
            for t,c in d.items(): w[NV+NCL.index(t)]=c
            out.append(w)
        if '1' in mode: eq(inc)
        if '2' in mode: nn({7:1/27,8:1/27,9:1/27},{5:1/27})
        if 'A' in mode: eq(llp)
        if 'B' in mode: nn({7:1/18,8:1/18},{4:1/6,5:1/18,6:1/54})
        if 'u' in mode: nn({},{4:1/6})
        if 'o' in mode: nn({7:1/18,8:1/18},{5:1/18,6:1/18})
        if 'C' in mode: eq(abp)
        if 'D' in mode: nn({7:1/6,8:1/6},{6:1/6})
        return np.array(out)
    return extra
def hook(B):
    import os; return make(B.P,os.environ.get('MODE',''))
def mbox(mode,b=None):
    b=dict(b or {}); 
    def up(t,m): lo,hi=b.get(t,(0,{0:112,1:126,2:126}[t])); b[t]=(lo,min(hi,m))
    if '2' in mode: up(0,111);up(2,125)
    if 'B' in mode: up(0,110)
    if 'D' in mode: up(1,125);up(2,125)
    return b
if __name__=='__main__':
    f=lambda r:None if r[1] is None else (round(r[0],3),np.round(r[1][0],2),np.round(r[1][1],2))
    B=pickle.load(open('B22x.pkl','rb')); print(B.P.NV)
    for mode in ['1BuD','1BoD','2BuD','2BoD']:
        B.extra=make(B.P,mode)
        t=time.time(); print(mode,f(B.solve(mbox(mode),T=342,maxr=10)),round(time.time()-t,1),len(B.act),flush=True)
