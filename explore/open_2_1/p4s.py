from p4 import *; from ksdp import readK
import sys
class S4:
    def __init__(s,P,lines,states=('11','10','01','00'),acts=None):
        s.P=P; s.N=P.N; s.W=np.zeros((len(lines),P.N)); 
        for i,l in enumerate(lines): s.W[i,np.array(l)+1]=1
        s.W1=s.W.copy(); s.W1[:,0]=-1     # t-1 functional
        s.acts=acts or P.act; s.C=[];s.seen=set(); s.st=[]
        NV=P.NV; s.NV=NV
        s.L=[]  # psd list: (anchor, state, blocks)
        for i in s.acts:
            p=P.pairs[i]; bl=s.blocks(p)
            for sg in states:
                if sg=='01' and p['swap']==i: continue
                s.L.append((i,sg,bl)); 
            print('pair',i,'blocks',sorted(b.shape[1] for b in bl)[::-1],flush=True)
    def comb(s,p,sg):
        "list of (var array per orbital, sign); var -1 = const"
        return {'11':[(p['V'],1)],'10':[(p['A'],1),(p['V'],-1)],'01':[(p['B'],1),(p['V'],-1)],'00':[(p['M2'],1),(p['A'],-1),(p['B'],-1),(p['V'],1)]}[sg]
    def blocks(s,p,seed=1):
        rng=np.random.default_rng(seed); lab=p['lab'];k=p['k'];n=s.N; Z=rng.standard_normal(k)[lab]; w,U=np.linalg.eigh(Z); out=[];sig=set();i=0
        Zs=[rng.standard_normal(k)[lab] for _ in range(6)]
        while i<n:
            j=i
            while j<n and w[j]-w[i]<1e-7: j+=1
            v=U[:,i:j]@rng.standard_normal(j-i); Q=v[:,None]/np.linalg.norm(v)
            while True:
                B=np.concatenate([Q]+[Zz@Q for Zz in Zs],axis=1); Q2,sv,_=np.linalg.svd(B,full_matrices=False); Q2=Q2[:,sv>1e-8*sv[0]]
                if Q2.shape[1]==Q.shape[1]: break
                Q=Q2
            ky=(Q.shape[1],tuple(np.round(np.sort(np.linalg.eigvalsh(Q.T@Z@Q)),5))); i=j
            if ky in sig: continue
            sig.add(ky); out.append(Q)
        return out
    def addc(s,idx,co):   # idx var ids, -1 const
        v=np.zeros(s.NV+1); np.add.at(v,idx,co); v=np.round(v,9); m=np.abs(v[:-1]).max()
        if m==0: return 0
        t=v.tobytes()
        if t in s.seen: return 0
        s.seen.add(t); s.C.append(v); return 1
    def quad(s,p,sg,a,b):
        ia=np.nonzero(a)[0]; ib=np.nonzero(b)[0]; sub=p['lab'][np.ix_(ia,ib)].ravel(); w=np.outer(a[ia],b[ib]).ravel(); I=[];C=[]
        for v,g in s.comb(p,sg): I.append(v[sub]);C.append(g*w)
        return np.concatenate(I),np.concatenate(C)
    def separate(s,y,tol=1e-5,maxper=60):
        tot=0; yy=np.r_[y,1.0]; worst=0
        for i,sg,_ in s.L:
            p=s.P.pairs[i]; val=sum(g*yy[v] for v,g in s.comb(p,sg)); M=val[p['lab']]
            sc=max(M[0,0],1e-6)
            F=s.W1@M       # rows x points: E[sg (t-1) x_c], col 0 : E[sg(t-1)]
            G=F[:,[0]]-F   # (1-x_c)
            H=s.W1@M@s.W1.T; d=np.diag(H)-F[:,0]; H[np.diag_indices_from(H)]=d   # (t-1)(t-2)
            e=np.eye(s.N); 
            cand=[]
            for A,kind in ((F,'F'),(G,'G'),(H,'H')):
                fl=np.where(A.ravel()<-tol)[0]
                if len(fl)==0: continue
                _,ui=np.unique(np.round(A.ravel()[fl],8),return_index=True); fl=fl[ui]
                for z in fl: cand.append((A.ravel()[z],kind,divmod(int(z),A.shape[1])))
            # product bounds: M>=0, M[c,c]-M[c,d]>=0, 1-..: sg*(1-xc)(1-xd)
            dg=M[0]; B1=dg[:,None]-M; B2=M[0,0]-dg[:,None]-dg[None,:]+M
            for A,kind in ((M,'M'),(B1,'B'),(B2,'D')):
                fl=np.where(A.ravel()<-tol)[0]
                if len(fl)==0: continue
                _,ui=np.unique(np.round(A.ravel()[fl],8),return_index=True); fl=fl[ui]
                for z in fl: cand.append((A.ravel()[z],kind,divmod(int(z),s.N)))
            cand.sort(key=lambda c:c[0]); 
            if cand: worst=min(worst,cand[0][0])
            n0=0
            for v,kind,(r,c) in cand:
                if n0>=maxper: break
                if kind=='F': n0+=s.addc(*s.quad(p,sg,s.W1[r],e[c]))
                elif kind=='G': n0+=s.addc(*s.quad(p,sg,s.W1[r],e[0]-e[c]))
                elif kind=='H':
                    b=s.W1[c].copy(); 
                    if r==c: b[0]-=1
                    n0+=s.addc(*s.quad(p,sg,s.W1[r],b))
                elif kind=='M': n0+=s.addc(*s.quad(p,sg,e[r],e[c]))
                elif kind=='B': n0+=s.addc(*s.quad(p,sg,e[r],e[0]-e[c]))
                else: n0+=s.addc(*s.quad(p,sg,e[0]-e[r],e[0]-e[c]))
            tot+=n0
        return tot,worst
    def counteq(s,J,m):
        "sum_{J} x = m exactly"
        jv=np.zeros(s.N); jv[J]=1; jv[0]=-m; out=set(); e=np.eye(s.N)
        for i,sg,_ in s.L:
            p=s.P.pairs[i]; seen=set()
            for o,(c,d) in enumerate(p['rep']):
                for z in (c,d):
                    if z in seen: continue
                    seen.add(z)
            cls=conn(s.N,p['H'])[2]
            for z in cls:
                I,C=s.quad(p,sg,jv,e[z]); v=np.zeros(s.NV+1); np.add.at(v,I,C); out.add(np.round(v,9).tobytes())
        E=np.array([np.frombuffer(b) for b in out]); return E
    def prep(s):
        NV=s.NV; s.psd=[]
        for i,sg,bl in s.L:
            p=s.P.pairs[i]; fl=p['lab'].ravel(); order=np.argsort(fl,kind='stable'); st=np.r_[0,np.cumsum(np.bincount(fl,minlength=p['k']))]
            for Q in bl:
                m=Q.shape[1]
                key=(i,id(Q))
                if not hasattr(s,'cc'): s.cc={}
                if key not in s.cc:
                    C=np.zeros((m*m,p['k'])); R,Cc=order//s.N,order%s.N
                    for a in range(m):
                        for b in range(a,m):
                            C[a*m+b]=np.bincount(fl,weights=np.outer(Q[:,a],Q[:,b]).ravel(),minlength=p['k']); C[b*m+a]=C[a*m+b]
                    C=(C+C.reshape(m,m,-1).transpose(1,0,2).reshape(m*m,-1))/2
                    s.cc[key]=C
                C=s.cc[key]; X=np.zeros((m*m,NV+1))
                for v,g in s.comb(p,sg): np.add.at(X.T,v,g*C.T)
                s.psd.append((m,X))
    def solve(s,obj,eq=None,rounds=10,verbose=False,tol=1e-5,maxper=60):
        if not hasattr(s,'psd'): s.prep()
        for r in range(rounds):
            y=cp.Variable(s.NV); cons=[y>=0,y<=1]
            if s.C: A=np.array(s.C); cons.append(csr_matrix(A[:,:-1])@y+A[:,-1]>=0)
            if eq is not None:
                q,rr=np.linalg.qr(eq.T); 
                cons.append(csr_matrix(eq[:,:-1])@y+eq[:,-1]==0)
            for m,X in s.psd: cons.append(cp.reshape(csr_matrix(np.where(abs(X[:,:-1])>1e-11,X[:,:-1],0))@y+X[:,-1],(m,m),order='C')>>0)
            t=time.time(); pr=cp.Problem(cp.Minimize(obj@y),cons)
            try: pr.solve(solver=cp.CLARABEL,verbose=verbose)
            except Exception as e: print('fail',str(e)[:60]); return None
            if y.value is None: print(pr.status); return pr.status
            tot,w=s.separate(y.value,tol,maxper)
            print('round',r,pr.status,round(pr.value,4),'cons',len(s.C),'added',tot,'worst',round(w,6),'t',round(time.time()-t,1),flush=True)
            s.y=y.value
            if tot==0: break
        return pr.value
if __name__=='__main__':
    g=readK('G.txt')[0]['gens']; P=P4(820,g,np.r_[np.zeros(280,int),np.ones(540,int)])
    L=[list(map(int,l.split())) for l in open('tl_herm.txt')]
    a=eval(sys.argv[1]); st=sys.argv[2].split(','); S=S4(P,L,st,a or None); obj=np.zeros(P.NV); obj[0]=280;obj[1]=540
    m=eval(sys.argv[3]); eq=None
    if m is not None: eq=S.counteq(np.arange(281,821),m)
    S.solve(obj,eq,rounds=int(sys.argv[4]))
