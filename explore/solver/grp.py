import pickle,numpy as np,collections,itertools as it
D=pickle.load(open('rows2.pkl','rb'));off=D['off'];typ=np.searchsorted(off,np.arange(off[-1]),side='right')-1
R=D['R'][1]['rows']; Q=R[(R[:,0]==R[0][0])&(R[:,1]==R[0][1])]
trip=collections.defaultdict(list)
for i,r in enumerate(Q): trip[tuple(r[3:6].tolist())].append(i)
G=list(trip); print(len(G),[len(v) for v in trip.values()])
oth=sorted(set(Q[:,6:].ravel().tolist())); of={i:g for g,v in enumerate(trip.values()) for i in v}
pat={}
for z in oth:
    c=collections.Counter(of[i] for i in range(108) if z in Q[i]); pat[z]=c
print('patterns',collections.Counter((int(typ[z]),tuple(sorted(c.values()))) for z,c in pat.items()))
A=np.zeros((12,12),int); B=np.zeros((12,12),int)
for a in range(12):
    for b in range(12):
        if a!=b: A[a,b]=len(set(G[a])&set(G[b])); B[a,b]=sum(1 for c in pat.values() if a in c and b in c)
print('common U3(3)\n',A); print('common other members\n',B)
