import sys,pickle; from sdp3 import *
D=pickle.load(open('rows1.pkl','rb')); n,g,typ,pos,off=load('/tmp/a/psu43-2-covering-numbers/data/2_1/rep.txt',[0,1,2])
R=[r['rows'] for r in D['R'] if r['o']==10][0]; H=np.unique(R[:,:4],axis=0); print(H.shape)
an=eval(sys.argv[1])
P=P3(n,g,typ,[1,1,1],[pos[H]],an); P.solve()
