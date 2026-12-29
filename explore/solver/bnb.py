"""parallel best-first branch and bound on exact class counts. usage: bnb.py boxpickle T secs out [initbox]"""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,pickle,time,numpy as np,multiprocessing as mp,heapq,contextlib,io
from bb import *
B=None
def init(fn):
    global B
    if B is None: B=pickle.load(open(fn,'rb'))
    if len(sys.argv)>6: B.extra=getattr(__import__(sys.argv[6]),'hook')(B)
def work(a):
    box,T,scale=a; t=time.time(); 
    fix={k:v for k,v in box.items()}
    r=B.solve(fix,T=T,stop=T+0.02,maxr=12)
    if r[0] is None: r=B.solve(fix,T=None,stop=T+0.02,maxr=12)
    return box,r,time.time()-t
def split(box,cnt,T):
    # choose class: largest scaled distance of box ends
    best=None
    for t,(lo,hi) in box.items():
        if lo==hi: continue
        w=hi-lo; c=min(max(cnt[t],lo),hi); s=min(w,12)+3*min(c-lo,hi-c)+ (0.2*w)
        if best is None or s>best[0]: best=(s,t,lo,hi,c)
    if best is None: return None
    _,t,lo,hi,c=best; m=int(np.floor(c)); 
    if m>=hi: m=hi-1
    if m<lo: m=lo
    if hi-lo>8 and (m==lo or m==hi-1): m=lo+max(1,(hi-lo)//6) if m==lo else hi-1-max(1,(hi-lo)//6)
    a=dict(box);b=dict(box); a[t]=(lo,m); b[t]=(m+1,hi); return a,b
def feas(box,T): return sum(v[0] for v in box.values())<=T
def tight(box,T):
    s=sum(v[0] for v in box.values()); return {k:(lo,min(hi,T-s+lo)) for k,(lo,hi) in box.items()}
if __name__=='__main__':
    fn,T,secs,out=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]
    B=pickle.load(open(fn,'rb')); sz=[len(F) for F in B.P.fib]
    if os.path.exists(out): st=pickle.load(open(out,'rb'))
    else: st=dict(open=[(0,0,tight(eval(sys.argv[5]) if len(sys.argv)>5 else {t:(0,z) for t,z in enumerate(sz)},T))],closed=[],stuck=[],n=1)
    if len(sys.argv)>7: st['open']+=[(x[1] or 0,-1-i,x[0]) for i,x in enumerate(st['stuck'])]; st['stuck']=[]
    t0=time.time(); pool=mp.get_context('fork').Pool(4,init,(fn,)); pend=0; H=st['open']; heapq.heapify(H); res=[]; low=None; run=[]
    nd=0
    while (H or run) and True:
        while H and len(run)<int(os.environ.get('NP','8')) and time.time()-t0<secs:
            v,i,b=heapq.heappop(H); run.append((v,i,b,pool.apply_async(work,((b,T,None),))))
        if not run: break
        time.sleep(0.05); nr=[]
        for v,i,b,h in run:
            if not h.ready(): nr.append((v,i,b,h)); continue
            box,(val,sol),tm=h.get(); nd+=1
            if os.environ.get('VERB'): print({k:v for k,v in b.items() if v!=(0,sz[k])},None if val is None else round(val,2),None if sol is None else np.round(sol[0],1).tolist()+np.round(sol[1],1).tolist(),round(tm),flush=True)
            if val is None: 
                sp=split(b,[ (x[0]+x[1])/2 for x in (b[k] for k in sorted(b))],T); val=v
                if sp is None: st['stuck'].append((b,None)); continue
            elif val>T+0.01: st['closed'].append((val,b)); continue
            else: sp=split(b,sol[0],T)
            if sp is None: st['stuck'].append((b,val,sol)); continue
            for c in sp:
                if feas(c,T): c=tight(c,T); st['n']+=1; heapq.heappush(H,(max(v,val),st['n'],c))
        run=nr
    pool.terminate(); st['open']=H; pickle.dump(st,open(out,'wb'))
    print('nodes',nd,'open',len(H),'closed',len(st['closed']),'stuck',len(st['stuck']),'lowest open',H[0] if H else None,round(time.time()-t0,1))
    import collections
    print('stuck sample',[(tuple(v[0] for v in x[0].values()),x[1]) for x in sorted(st['stuck'],key=lambda z:z[1] or 0)][:12])
    if H: print('open hist',collections.Counter(int(h[0]) for h in H))
