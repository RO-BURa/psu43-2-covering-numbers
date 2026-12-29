from bb import *
from math import comb
def capf(x,y):
    h=x//2; h2=max(0,(x-2)//2) if x>=2 else 0
    c8a={5:6*min(9,h),6:min(45,h),9:(6+min(12,h2)) if x>=2 else 0}
    c10={6:min(36,(x*x)//4),7:36 if x>=2 else 0,8:min(36,h)}
    c8b={5:([0,0,1,3,6,8,11,15,20,24,29,35,42,48,55,63]+[72]*200)[y],8:max(45+comb(min(max(y-2,0),10),2),comb(min(y,10),2)) if y>=2 else 0,9:min(24,y//2)}
    return c8a,c10,c8b
FC=[0,0,1,3,6,7,9,12,16,19,22,26,30]
def make(P,core,ncl):
    mv=mover(P); P.move=lambda A,x,y: mv(A,x,y)
    rows=[]
    for R,N in zip(P.rows,(51030,163296,204120)):
        r=R[0]; ty=P.typ[r]; assert ty[0]==ty[1]; rows.append(N*phirow(P,r[0],r[1],r[2:]))
    # number of non-collinear pairs of omitted lines >= C(y,2)-FC[y]  (4536 such pairs)
    r=P.rows[2][0]; nl=4536*phirow(P,r[0],r[1],[]); P.move=None
    def extra(s,box):
        x=162-box.get(1,(0,162))[0]; y=112-box.get(0,(0,112))[0]; out=[]
        for v,cap,N in zip(rows,capf(x,y),(51030,163296,204120)):
            w=np.zeros(P.NV+len(ncl)+1); w[:P.NV]=-v[:-1]; w[-1]=-v[-1]
            for t,c in cap.items(): w[P.NV+ncl.index(t)]=c
            if N==51030 and x==18: w[P.NV+ncl.index(5)]=48; w[-1]+=6   # at most one c5 has its 18 L3(4)'s all omitted
            out.append(w/N*10)
        ylo=112-box.get(0,(0,112))[1]
        if ylo<13:
            w=np.zeros(P.NV+len(ncl)+1); w[:P.NV]=nl[:-1]; w[-1]=nl[-1]-(comb(ylo,2)-FC[ylo]); out.append(w/100)
        return np.array(out)
    return extra

def hook(B): return make(B.P,[0,1,2,4],[t for t in range(10) if t not in (0,1,2,4)])
