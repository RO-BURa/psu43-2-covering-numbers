from tau2a import *
n,g,typ,pos,off=load(FN,[3,4,6]); R=D['R'][3]['rows']
P=P3(n,g,typ,[1,1,0],[pos[R]],[0,1,2])
import sys
for m in map(int,sys.argv[1:]): print('m',m); P.solve(extra=fixcount([2],m))
