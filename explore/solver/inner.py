import sys; from common import *; import pickle
fn,out=sys.argv[1:3]; D=load(fn); cyc={}
for c in D['cls']:
    if c['mx'] and any(c['inN']) and c['o']>1:
        k=tuple(c['fix']); cyc.setdefault(k,c['o'])
R=[]
for k,o in cyc.items():
    r=orbit(k,D['gens']); R.append(dict(o=o,rows=np.array(r,dtype=np.int32))); print(o,len(r),np.bincount(D['typ'][r[0]] if False else D['typ'][list(k)],minlength=len(D['sz'])))
pickle.dump(dict(sz=D['sz'],names=D['names'],off=D['off'],R=R),open(out,'wb'))
