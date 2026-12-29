from tl import *; from rp import *; import sys
n,g,typ,pos,off=load(FN,[5,6]); T=tangents()
L=np.array([[q]+sorted(l) for q,p in T.items() for l in p])
P=P3(n,g,typ,[1,1],[pos[L]],[0,1]); C=rowpairs(P,[pos[L]])
ex0=lambda s,x: [C[:,:-1]@x+C[:,-1]>=0]
P.solve(extra=ex0)
for m in [54,63,70,80,85]: print('m',m); P.solve(extra=lambda s,x: ex0(s,x)+fixcount([1],m)(s,x))
