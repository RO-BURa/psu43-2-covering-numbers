import sys,os; os.environ['OPENBLAS_NUM_THREADS']='1'; sys.path[:0]=['/root/pkg/code','/root/w']
from cases import *; from make_cert import *; import ex23,pickle,multiprocessing as mp, certio
FN='/tmp/a/psu43-2-covering-numbers/data/2_3/rep.txt'
def init():
    global G; B=pickle.load(open('M3.pkl','rb')); B.extra0=ex23.hook(B); G=Gen(Setup('2_3',FN),B); G.B.w0=G.B.w.copy()
def work(job):
    B=G.B; P=B.P; ncl=[t for t in range(10) if t not in (0,1,2,4)]
    B.w=B.w0.copy(); B.w[P.NV+ncl.index(3)]=0
    if job.get('c5min'): B.w[P.NV+ncl.index(5)]=73/81
    def ex(s,box):
        o=B.extra0(s,box); w=np.zeros(P.NV+7); w[-1]=-1
        if job.get('c5min'): w[P.NV+ncl.index(5)]=1/81; return np.r_[o,w[None]]
        if job.get('BU'): w[P.x[2]]=162/120; w[P.x[3]]=540/120; return np.r_[o,w[None]]
        return o
    B.extra=ex
    try: return job,certify(G,job,verbose=False)
    except Exception as e: import traceback; return job,(None,traceback.format_exc()[-300:])
if __name__=='__main__':
    old=pickle.load(open('cert3.pkl','rb')); good=[(dict(T=268,box=b),c) for b,c,x in old if c is not None and x>268]; bad=[dict(T=268,box=b) for b,c,x in old if c is None or x<=268]
    jobs=bad+[dict(T=269,box={},c5min=True,noT=True),dict(T=269,box={1:(162,162)}),dict(T=269,box={1:(0,161)},BU=True)]; print(len(good),len(bad)); t=time.time()
    with mp.Pool(3,init) as p:
        for job,(c,x) in p.imap_unordered(work,jobs):
            print(job,x,None if c is None else len(c),round(time.time()-t),flush=True)
            if c is not None and x>job['T']: good.append((job,c))
    M=Setup('2_3',FN).M; certio.write('/root/pkg/data/cert_2_3.gz',M,good); print(len(good),os.path.getsize('/root/pkg/data/cert_2_3.gz'))
