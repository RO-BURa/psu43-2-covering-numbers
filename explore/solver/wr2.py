import sys,pickle; sys.path[:0]=['/root/pkg/code','/root/w']; sys.dont_write_bytecode=True
from cases import Setup; import certio
o=[];
for f in ('cert2_done.pkl','cert2_0.pkl','cert2_1.pkl'):
    for j,c in pickle.load(open(f,'rb')):
        if all(j!=k for k,_ in o): o.append((j,c))
print(len(o),[j['mode'] for j,_ in o]); M=Setup('2_2','/root/pkg/data/2_2/rep.txt').M; certio.write('/root/pkg/data/2_2/certificates.gz',M,o)
