import sys,os; os.environ['OPENBLAS_NUM_THREADS']='1'; sys.path[:0]=['/root/pkg/code','/root/w']
from cases import *; from make_cert import *; import ex23,pickle,multiprocessing as mp
def init():
    global G; B=pickle.load(open('M3.pkl','rb')); B.extra=ex23.hook(B); G=Gen(Setup('2_3','/tmp/a/psu43-2-covering-numbers/data/2_3/rep.txt'),B)
def work(b): 
    try: return b,certify(G,dict(T=268,box=b),verbose=False)
    except Exception as e: return b,(None,repr(e))
if __name__=='__main__':
    st=pickle.load(open('bnb23n.pkl','rb')); L=[x[1] for x in st['closed']]+[x[0] for x in st['stuck']]
    L=[{t:b[k] for k,t in enumerate([0,1,2,4])} for b in L]; out=[]; t=time.time()
    with mp.Pool(4,init) as p:
        for b,(c,x) in p.imap_unordered(work,L):
            out.append((b,c,x)); 
            if c is None or x<=268: print('BAD',b,x,flush=True)
            if len(out)%50==0: print(len(out),round(time.time()-t),flush=True)
    pickle.dump(out,open('cert3.pkl','wb')); print('done',len(out),min(x for b,c,x in out if c is not None),sum(len(c) for b,c,x in out if c))
