import pickle,numpy as np,collections
from ortools.sat.python import cp_model
D=pickle.load(open('rows2.pkl','rb'));off=D['off'];typ=np.searchsorted(off,np.arange(off[-1]),side='right')-1
def run(ri,skip,name,limits):
    R=D['R'][ri]['rows']; key=tuple(R[0][:2]); S=R[(R[:,0]==key[0])&(R[:,1]==key[1])]; S=S[:,[i for i in range(S.shape[1]) if i>1 and typ[S[0][i]] not in skip]]
    mem=sorted(set(S.ravel().tolist())); ct=collections.Counter(typ[m] for m in mem); print(name,S.shape,dict(ct))
    for lim in limits:
        m=cp_model.CpModel(); x={z:m.NewBoolVar('') for z in mem}
        for r in S.tolist(): m.AddBoolOr([x[z] for z in r])
        for t,k in lim.items(): m.Add(sum(x[z] for z in mem if typ[z]==t)==k)
        m.Minimize(sum(x.values())); s=cp_model.CpSolver(); s.parameters.num_workers=4; s.parameters.max_time_in_seconds=15; st=s.Solve(m)
        print('  ',lim,s.StatusName(st),s.ObjectiveValue() if st in (2,4) else None,s.BestObjectiveBound(),dict(collections.Counter(int(typ[z]) for z in mem if st in (2,4) and s.Value(x[z]))))
run(1,(3,),'LL',[{}]+[{4:k} for k in range(7)]); run(6,(),'Lb',[{}]); run(8,(),'ab',[{}]); run(3,(),'bb',[{}]); run(5,(),'aa',[{}])
