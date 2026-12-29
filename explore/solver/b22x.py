import sys; from p22 import *; from bb import Box
core=[0,1,2,3,4,5,6]; P=setup('rows2.pkl',FN2,core,[1,3,5,6,7,8],[0,1,2,3,4,5,6]); t=time.time()
B=Box(P); print('box',time.time()-t,flush=True); pickle.dump(B,open('B22x.pkl','wb'))
f=lambda r:None if r[1] is None else (round(r[0],3),np.round(r[1][0],2),np.round(r[1][1],2))
print(f(B.solve(verbose=True)),flush=True)
