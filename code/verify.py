"""Exact verification (integers and fractions only; numpy/scipy are used for integer arrays and connected components).
usage: python3 verify.py 2_1|2_2|2_3 data/2_x/rep.txt data/2_x/cover.txt data/2_x/certificates.gz [part i of k]"""
import sys, time, collections, numpy as np
from fractions import Fraction as Fr
from model import load, row_orbits, PHI
from cases import Setup
from make_ref import count_ref
import certio
name,rep,cov,crt=sys.argv[1:5]; part=(int(sys.argv[5]),int(sys.argv[6])) if len(sys.argv)>6 else (0,1); t0=time.time(); DEN=2**80
def ok(c,msg):
    print(('ok    ' if c else 'FAIL  ')+msg,flush=True)
    if not c: sys.exit('VERIFICATION FAILED')
S=Setup(name,rep); M=S.M; sz=M.sz; inner=row_orbits(rep,inner=True); prof=lambda R:np.bincount(M.gtyp[R[0]],minlength=len(sz)).tolist()
print('classes (index):',sz,' core:',M.core,' variables:',M.NY,'+',len(M.nc))
for k,(o,R) in enumerate(S.orb): print('  outer rows %d: order %d, %d rows, members per class %s'%(k,o,len(R),prof(R)))
for k,(o,R) in enumerate(inner): print('  inner rows %d: order %d, %d rows, members per class %s'%(k,o,len(R),prof(R)))
# ---------- upper bound
F=np.zeros(sum(sz),bool); w=[l for l in open(cov) if l.strip() and not l.startswith('#')]
for l in w:
    for z in l.split():
        if z.lstrip('-').isdigit(): F[int(z)]=True
UP={'2_1':360,'2_2':343,'2_3':549}[name]; T={'2_1':338,'2_2':342,'2_3':268}[name]
ok(F.sum()==UP and all(F[R].any(1).all() for _,R in S.orb),'the listed %d members meet every outer row'%UP)
# ---------- facts used in the case distinctions
def pairrows(r,extra=()):
    R=S.orb[r][1]; return R[(R[:,0]==R[0][0])&(R[:,1]==R[0][1])]
def cnt(Q,t): return collections.Counter(Q[:,M.gtyp[Q[0]]==t].ravel().tolist())
if name=='2_3':
    R=S.orb[2][1]; ok(prof(R)==[0,0,0,1,0,1,0,0,0,0] and len(R)==22680 and set(np.bincount(R[:,0])[M.off[3]:M.off[4]])=={81} and set(np.bincount(R[:,1])[M.off[5]:M.off[6]])=={8} and len(set(map(tuple,R.tolist())))==22680,'order 24: every point is in 81 rows {point, member of class 5}, every member of class 5 in 8')
    R=inner[2][1]; ok(prof(R)==[0,1,1,0,1,0,0,0,0,0],'order 7 rows: one A, one B, one U3(3)')
    Q=R[R[:,0]==M.off[1]]; ok(len(Q)==120==len(set(Q[:,1]))==len(set(Q[:,2])),'an A lies in 120 of them, with 120 different B and 120 different U3(3)')
    ok(all(M.gtyp[S.orb[r][1][0]].tolist().count(3)==0 for r in S.rowids),'the rows used in the certificates contain no points')
    R=S.orb[4][1]; h=set(map(tuple,R[:,:2].tolist())); adj=np.ones((112,112),bool); np.fill_diagonal(adj,False)
    for a,b in h: adj[a,b]=adj[b,a]=False
    c=adj.astype(int); lam=(c@c)[adj]; gq=set(lam)=={2} and all(adj[np.ix_(K,K)].sum()==12 and set(np.delete(c[K].sum(0),K))=={1} for a in range(112) for b in np.nonzero(adj[a])[0] for K in [[a,b]+np.nonzero(adj[a]&adj[b])[0].tolist()])
    ok(gq and set(c.sum(0))=={30},'collinear lines: cliques of size 4, a line off a clique is collinear with exactly one of its members')
elif name=='2_2':
    Q=pairrows(6); ok(len(Q)==27 and all(set(cnt(Q,t).values())=={1} and len(cnt(Q,t))==27 for t in (5,7,8,9)) and set(M.gtyp[Q[0]])=={0,2,5,7,8,9},'a pair (line, b) has 27 rows; a member of class 5,7,8,9 lies in at most one of them')
    Q=pairrows(8); ok(len(Q)==36 and all(max(cnt(Q,t).values())==6 for t in (6,7,8)) and set(M.gtyp[Q[0]])=={1,2,6,7,8},'a pair (a, b) has 36 rows; a member of class 6,7,8 lies in at most 6 of them')
    Q=pairrows(1); c4=cnt(Q,4); U=sorted(c4); oth=[z for t in (5,6,7,8) for z in cnt(Q,t)]
    ok(len(Q)==108 and len(set(Q[:,2]))==1 and set(M.gtyp[Q[0]])=={0,3,4,5,6,7,8} and [max(cnt(Q,t).values()) for t in (4,5,6,7,8)]==[18,6,2,6,6],'a pair of collinear lines has 108 rows, all with the same point; coverage 18,6,2,6,6 for classes 4..8')
    trip=collections.defaultdict(list)
    for i,r in enumerate(Q): trip[tuple(r[M.gtyp[r]==4])].append(i)
    ends={u:frozenset(g for g in trip if u in g) for u in U}      # U3(3) = edge of a graph on the groups
    comp=[]; todo=set(trip)
    while todo:
        c={min(todo)}
        while True:
            n=c|{h for e in ends.values() if e&c for h in e}
            if n==c: break
            c=n
        comp.append(c); todo-=c
    good=len(trip)==12 and all(len(v)==9 for v in trip.values()) and all(len(e)==2 for e in ends.values()) and len(set(ends.values()))==18 and len(comp)==2
    for c in comp:                                                # each component is K_{3,3}
        a=min(c); far={next(iter(e-{a})) for e in ends.values() if a in e}; near=c-far
        good&=len(near)==len(far)==3 and {frozenset((x,y)) for x in near for y in far}<=set(ends.values())
        for z in oth:                                             # no other member meets both sides of the component
            m={g for g in c for i in trip[g] if z in Q[i]}; good&=not(m&near and m&far)
    one=all(sum(z in Q[i] for i in trip[g])<=1 for z in oth for g in trip)
    ok(good and one,'they fall into 12 groups of 9; the U3(3) are the 18 edges of two K_{3,3} on the groups; another member has at most one row in a group and never meets both sides of a K_{3,3}')
# covers without the socle: weights on the row orbits, total weight on a member at most 1
WT={'2_1':{(0,0,0,1,1,0,1,0,0,0,0,0):162,(0,0,0,0,0,1,10,0,0,9,0,0):7,(2,1,1,0,0,0,0,0,0,0,1,1):56,(0,0,0,0,0,2,2,1,1,1,2,2):119,(0,2,2,0,0,1,2,0,0,1,0,0):35},
    '2_2':{(1,0,1,0,0,1,0,1,1,1):56,(1,1,0,1,0,0,0,0,0,0):56,(0,1,1,0,0,0,2,1,1,0):70,(0,0,0,0,1,0,0,1,1,0):540}}
if name in WT:
    W=WT[name]; allp=[tuple(prof(R)) for _,R in S.orb+inner]
    ok(all(p in allp for p in W) and all(sum(c*p[t] for p,c in W.items())<=sz[t] for t in range(len(sz))),'covers without the socle have at least %d members (class linear program)'%sum(W.values()))
# ---------- certificates
def vec(d,job,extra):
    if d[0]=='X': return extra[d[1]]
    if d[0]=='L': return M.ineq_L(d[1])
    if d[0]=='R':
        assert S.has_row(d[2],d[3]); return M.ineq_R(d[1],d[3],d[4],d[5],S.pairs[d[2]]['cnt'])
    if d[0]=='C': return M.ineq_C(d[1],d[2],d[3],*count_ref(M,d[4],job))
    if d[0]=='S': return M.ineq_S(d[1],d[2],d[3])
jobs=[]; low=None; ncer=0; nin=0; cache={}
for k,(job,lines) in enumerate(certio.read(crt)):
    jobs.append(job)
    if k%part[1]!=part[0]: continue
    extra=S.extra(job); acc=np.zeros(M.W,object)
    for f in lines:
        l=int(f[0]); assert l>0; key=' '.join(f[1:]); v=cache.get(key) if f[1]!='X' and f[1]!='C' else None
        if v is None:
            v=vec(certio.parse(M,f[1:]),job,extra)
            if f[1] in 'LR': cache[key]=v
        acc=acc+l*v; nin+=1
    r=S.weights(job)-np.array([Fr(z)/DEN for z in acc]); b=r[M.one]+sum(min(Fr(0),r[i]*int(M.hi[i])) for i in range(M.one))
    if not b>job['T']: ok(False,'certificate %d %s: bound %.6f'%(k,job,float(b)))
    ncer+=1; low=b-job['T'] if low is None else min(low,b-job['T'])
ok(ncer>0,'%d certificates (%d inequalities with positive multipliers) are correct; smallest margin %.6f'%(ncer,nin,float(low)))
# ---------- completeness of the case distinction
def covered(reg,boxes,Tm,cl):
    """every integer vector of counts in the region with sum <= Tm lies in one of the boxes"""
    st=[tuple(reg)]; n=0
    while st:
        g=list(st.pop()); n+=1; lo=sum(a for a,b in g)
        if lo>Tm: continue
        g=[(a,min(b,Tm-lo+a)) for a,b in g]
        if any(all(B[i][0]<=g[i][0] and g[i][1]<=B[i][1] for i in range(len(g))) for B in boxes): continue
        cut=None
        for B in boxes:
            if all(B[i][0]<=g[i][1] and g[i][0]<=B[i][1] for i in range(len(g))):
                for i in range(len(g)):
                    if g[i][0]<B[i][0]: cut=(i,B[i][0]-1); break
                    if B[i][1]<g[i][1]: cut=(i,B[i][1]); break
                break
        if cut is None: return False
        i,c=cut; a,b=g[i]; g1=list(g); g2=list(g); g1[i]=(a,c); g2[i]=(c+1,b); st+=[tuple(g1),tuple(g2)]
    return True
bx=lambda j,cl:[j['box'].get(t,(0,sz[t])) for t in cl]
if name=='2_3':
    plain=[j for j in jobs if not j.get('c5min') and not j.get('BU') and j['T']==268]; cl=M.core
    ok(covered([(0,sz[t]) for t in cl],[bx(j,cl) for j in plain],268,cl),'all points in F, at most 268 other members: the %d boxes cover all possible counts of the classes 0,1,2,4'%len(plain))
    ok(any(j.get('c5min') and j['T']==269 and not j['box'] and j.get('noT') for j in jobs),'a point is missing: 280 - v + c5 + rest >= 280 + (73/81) c5 + rest > 549')
    ok(any(j['T']==269 and not j.get('c5min') and not j.get('BU') and j['box']=={1:(162,162)} for j in jobs),'socle not in F, all A chosen: more than 269 members besides the points')
    ok(any(j['T']==269 and j.get('BU') and j['box']=={1:(0,161)} for j in jobs),'socle not in F, an A missing (so at least 120 B and U3(3)): more than 269 members besides the points')
    print('so sigma(U4(3).2_3) = 550: at least 549 members besides the socle, at least 550 without it')
elif name=='2_1':
    ok(any(j['T']==338 and not j['box'] for j in jobs),'at least 339 members besides the socle')
    print('so 340 <= sigma(U4(3).2_1) <= 361')
else:
    cl=M.core
    for m1 in '12':
        for m2 in ('A','Bu','Bo'):
            for m3 in 'CD':
                m=m1+m2+m3; js=[j for j in jobs if set(j['mode'])<=set(m) and j['T']==342]
                reg=[[0,sz[t]] for t in cl]
                if '2' in m: reg[0][1]=min(reg[0][1],111); reg[2][1]=min(reg[2][1],125)
                if 'B' in m: reg[0][1]=min(reg[0][1],110)
                if 'D' in m: reg[1][1]=min(reg[1][1],125); reg[2][1]=min(reg[2][1],125)
                ok(covered([tuple(z) for z in reg],[bx(j,cl) for j in js],342,cl),'case %s: %d certificates cover all possible counts'%(m,len(js)))
    print('so sigma(U4(3).2_2) = 344: at least 343 members besides the socle, at least 722 without it')
print('part %d of %d, %.0f s'%(part[0]+1,part[1],time.time()-t0)); print('ALL CHECKS PASSED')
