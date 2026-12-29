"""Floating-point search for a dual certificate (not part of the proof; verify.py checks the result exactly).
usage: CORE=0,1,2,3,4,5,6 [INNER=1] python3 code/solve.py data/2_1/rep.txt out_certificate.txt"""
import sys, numpy as np, cvxpy as cp
from fractions import Fraction as Fr
from scipy.optimize import linprog
from build import Model
M=Model(sys.argv[1]); L,names=M.constraints(); obj=M.objective(); n,K=M.n,M.K
A=[(M.lab==o).astype(float) for o in range(K)]
z=cp.Variable(M.NV)
def aff(d,c): return sum(float(v)*z[k] for k,v in d.items())+float(c)
lin=[aff(d,c)>=0 for d,c in L]
# moment matrix as affine function of z
Mz_terms=[(None,A[M.o00])]+[(M.svar[o],A[o]) for o in range(K) if M.svar[o]>=0]+\
         [(M.xvar[t],A[M.ext_border[t][0]]+A[M.ext_border[t][1]]) for t in M.xvar]
rng=np.random.default_rng(7); Zr=sum(rng.standard_normal()*(A[o]+A[o].T) for o in range(K)); w,V=np.linalg.eigh(Zr)
blocks=[];sig=set();k=0
while k<n:
    j=k
    while j<n and w[j]-w[k]<1e-7: j+=1
    v=V[:,k:j]@rng.standard_normal(j-k); B=np.array([A[o]@v for o in range(K)]+[A[o].T@v for o in range(K)]).T
    U,s,_=np.linalg.svd(B,full_matrices=False); Q=U[:,s>1e-8*s[0]]
    key=(Q.shape[1],tuple(np.round(np.sort(np.linalg.eigvalsh(Q.T@Zr@Q)),5)))
    k=j
    if key in sig: continue
    sig.add(key); blocks.append(Q)
print('block sizes',[Q.shape[1] for Q in blocks])
psd=[]
for Q in blocks:
    Mb=0
    for var,Am in Mz_terms:
        C=Q.T@Am@Q; C=(C+C.T)/2
        Mb=Mb+(C if var is None else z[var]*C)
    psd.append(Mb>>0)
objective=aff(obj,0)
prob=cp.Problem(cp.Minimize(objective),lin+psd); prob.solve(solver=cp.CLARABEL,tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10)
print('SDP',prob.status,prob.value)
# dual PSD matrix on the full space, projected onto the coherent algebra
Zf=sum(Q@c.dual_value@Q.T for Q,c in zip(blocks,psd)); Zf=(Zf+Zf.T)/2
zeta=np.array([(Zf*A[o]).sum()/M.size[o] for o in range(K)])
Zp=sum(zeta[o]*A[o] for o in range(K)); ev,EV=np.linalg.eigh(Zp); print('Z min eig',ev.min())
W=(EV*np.sqrt(np.clip(ev,0,None)))@EV.T
wc=np.array([(W*A[o]).sum()/M.size[o] for o in range(K)])
DEN=2**20
wi=[int(round(x*DEN)) for x in wc]
# exact Z' = W^T W from structure constants
p=M.structure_constants()
num=[0]*K
for a in range(K):
    if wi[a]==0: continue
    for b in range(K):
        if wi[b]==0: continue
        f=wi[a]*wi[b]; row=p[M.tr[a],b]
        for c in np.nonzero(row)[0]: num[c]+=f*int(row[c])
zeta_ex=[Fr(x,DEN*DEN) for x in num]
pc,pcoef=M.pair_with(zeta_ex)
# LP for multipliers lambda given Z'
NV=M.NV; nl=len(L)
Aco=np.zeros((NV,nl)); bco=np.zeros(nl)
for i,(d,c) in enumerate(L):
    for k2,v in d.items(): Aco[k2,i]=float(v)
    bco[i]=float(c)
ob=np.array([float(obj.get(v,0)) for v in range(NV)]); pcf=np.array([float(x) for x in pcoef])
hi=np.array([1.0]*M.NY+[float(M.sz[t]) for t in M.uid])
# vars: lambda (nl) >=0, m (NV) <=0 ; maximize -pc - b.lambda + hi.m  s.t. m_v <= r_v = ob_v - pcf_v - (A lambda)_v
cvec=np.concatenate([bco,-hi])
Aub=np.hstack([Aco,np.eye(NV)]); bub=ob-pcf
res=linprog(cvec,A_ub=Aub,b_ub=bub,bounds=[(0,None)]*nl+[(None,0)]*NV,method='highs')
print('LP bound',-float(pc)-res.fun)
lam=[Fr(int(round(x*2**30)),2**30) if x>1e-12 else Fr(0) for x in res.x[:nl]]
with open(sys.argv[2],'w') as f:
    f.write('# dual certificate: W = sum_c w_c A_c with w_c = num/%d ; lambda_i = num/2^30 per constraint\n'%DEN)
    f.write('den_w %d\n'%DEN); f.write('w '+' '.join(map(str,wi))+'\n')
    f.write('lambda '+' '.join(str(l.numerator*(2**30//l.denominator)) for l in lam)+'\n')
