import sys,os; sys.path[:0]=['/root/pkg/code','/root/w']
from cases import *; from make_cert import *; import ex22x,pickle,certio
FN='/tmp/a/psu43-2-covering-numbers/data/2_2/rep.txt'
C=[0,1,2,3,4,5,6]
jobs=[('1AC',{}),('1AD',{}),('1BC',{}),('2AC',{}),('2AD',{}),('2BC',{}),('1BoD',{})]
for m in ('1BuD','2BuD','2BoD'):
    st=pickle.load(open(f'bnb22_{m}.pkl','rb')); assert not st['open'] and not st['stuck']; jobs+=[(m,{k:v for k,v in b.items()}) for _,b in st['closed']]
J=[]
sz=[112,126,126,280,540,567,567]
for m,b in jobs:
    b=ex22x.mbox(m,b); b={t:v for t,v in b.items() if v!=(0,sz[t]) and not (t>2 and v[0]==0 and v[1]>200)}; J.append(dict(T=342,box=b,mode=m))
for j in J: print(j)
sel=int(sys.argv[1]); K=int(sys.argv[2])
B=pickle.load(open('M2.pkl','rb')); t=time.time(); S=Setup('2_2',FN); G=Gen(S,B); print('setup',time.time()-t,B.P.NV,S.M.NY,flush=True); done=pickle.load(open('cert2_done.pkl','rb')); out=[]
for k,j in enumerate(J):
    if k%K!=sel or any(j==o[0] for o in done): continue
    B.extra=ex22x.make(B.P,j['mode']); t=time.time()
    try: c,x=certify(G,j)
    except Exception as e: import traceback; traceback.print_exc(); c,x=None,None
    print(k,j,x,None if c is None else len(c),round(time.time()-t),flush=True)
    if c is not None and x>342: out.append((j,c)); pickle.dump(out,open(f'cert2_{sel}.pkl','wb'))
