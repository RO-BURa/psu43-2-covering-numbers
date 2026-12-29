import sys; import p23,p22; from bb import *
which=sys.argv[1]
if which=='3': P=p23.setup('rows3.pkl',p23.FN3,[0,1,2,4],[1,3,4],[0,1,2,3])
if which=='2': P=p23.setup('rows2.pkl',p22.FN2,[0,1,2,3,4,5,6],[1,3,5,6,7,8],[0,1,2,3,4,5,6])
t=time.time(); B=Box(P); print(time.time()-t,flush=True); pickle.dump(B,open('M%s.pkl'%which,'wb')); print('done')
