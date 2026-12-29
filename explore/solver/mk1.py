import sys; import p23; from bb import *
FN1='/tmp/a/psu43-2-covering-numbers/data/2_1/rep.txt'
P=p23.setup('rows1.pkl',FN1,[0,1,2,3,4,5,6],[int(x) for x in sys.argv[1].split(',')],[0,1,2,3,4,5,6])
t=time.time(); B=Box(P); print('box',time.time()-t,flush=True); pickle.dump(B,open('M1.pkl','wb'))
f=lambda r:None if r[1] is None else (round(r[0],3),np.round(r[1][0],2).tolist(),np.round(r[1][1],2).tolist())
print(f(B.solve({},T=360)),flush=True)
