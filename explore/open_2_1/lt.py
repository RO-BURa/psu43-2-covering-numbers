from ksdp import *; import sys
L=[list(map(int,l.split())) for l in open('tl_herm.txt')]; K=readK('lineT.txt'); l0=L[0]
for i in map(int,sys.argv[1:]):
    k=K[i]; T=k['T']; tau=len(T)
    if tau==0: continue
    for qin in (0,1):
        one=T+([0] if qin else []); zero=[x for x in l0 if x not in one]
        print('case',i,'tau',tau,'|K|',k['size'],'q in S' if qin else 'q out',end=' ',flush=True)
        P=KS(820,k['gens'],L,one,zero,tau=len(one)); P.solve()
