from tl import *
n,g,typ,pos,off=load(FN,[5,6]); T=tangents()
L=np.array([[q]+sorted(l) for q,p in T.items() for l in p])
np.savetxt('tl.txt',pos[L],fmt='%d'); pickle.dump((T,g,typ,pos,off),open('tl.pkl','wb'))
