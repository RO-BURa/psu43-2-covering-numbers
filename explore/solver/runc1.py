import sys,os; sys.path[:0]=['/root/pkg/code','/root/w']
from cases import *; from make_cert import *; import pickle,certio
FN='/tmp/a/psu43-2-covering-numbers/data/2_1/rep.txt'
B=pickle.load(open('M1.pkl','rb')); S=Setup('2_1',FN); G=Gen(S,B); print(B.P.NV,S.M.NY,flush=True); j=dict(T=338,box={},mode='')
c,x=certify(G,j); print(x,len(c)); os.makedirs('/root/pkg/data/2_1',exist_ok=True); certio.write('/root/pkg/data/2_1/certificates.gz',S.M,[(j,c)])
