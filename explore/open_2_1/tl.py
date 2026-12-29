from tau2a import *
import collections
# recover tangent lines from order-6 rows: rows at q: 54 = 6 lines x 9 points
R=D['R'][8]['rows'][:,:11]
def tangents():
    by=collections.defaultdict(list)
    for r in R.tolist(): by[r[0]].append(r[1:])
    T={}
    for q,rs in by.items():
        # line = 9-subset appearing in 9 rows
        cnt=collections.Counter()
        for i in range(len(rs)):
            for j in range(i):
                s=frozenset(rs[i])&frozenset(rs[j])
                if len(s)==9: cnt[s]+=1
        L=[s for s,c in cnt.items() if c==36]; assert len(L)==6
        # perp pairing
        prs={}
        for r in rs:
            for l in L:
                if l<=set(r):
                    n=next(iter(set(r)-l)); l2=next(m for m in L if n in m); prs[l]=l2
        assert all(prs[prs[l]]==l!=prs[l] for l in L)
        T[q]=prs
    return T
if __name__=='__main__':
    n,g,typ,pos,off=load(FN,[5,6]); T=tangents()
    L=np.array([[q]+sorted(l) for q,p in T.items() for l in p]); print(L.shape)
    P=P3(n,g,typ,[1,1],[pos[L]],[0,1]); P.solve()
    for m in [20,40,54,63,70,80,85]: print('m',m); P.solve(extra=fixcount([1],m))
