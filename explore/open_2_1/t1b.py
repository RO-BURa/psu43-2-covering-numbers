from bb import *
B=pickle.load(open('M1.pkl','rb')); T=int(sys.argv[1])
f=lambda r:None if r[1] is None else (round(r[0],3),np.round(r[1][0],1).tolist(),np.round(r[1][1],1).tolist())
for bx in eval(sys.argv[2]):
    t=time.time(); print(bx,f(B.solve(bx,T=T,maxr=20)),round(time.time()-t),flush=True)
