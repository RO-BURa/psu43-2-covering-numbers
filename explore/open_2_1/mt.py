# 3-pt with exact counts for tangent problem: min p for each m
from bb import *; from tl import *
n,g,typ,pos,off=load(FN,[5,6]); T=tangents(); L=np.array([[q]+sorted(l) for q,p in T.items() for l in p])
P=P3(n,g,typ,[1,1],[pos[L]],[0,1]); B=Box(P)
for m in range(60,80): 
    r=B.solve({1:(m,m)}); print(m,None if r[0] is None else round(r[0],3),end=' | ',flush=True)
