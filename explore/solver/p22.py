from p23 import *
FN2='/tmp/a/psu43-2-covering-numbers/data/2_2/rep.txt'
if __name__=='__main__':
    t=time.time(); core=eval(sys.argv[1]); an=eval(sys.argv[2])
    P=setup('rows2.pkl',FN2,core,list(range(9)),an); print(time.time()-t,flush=True)
    pickle.dump(P,open('P22.pkl','wb')); P.solve(); print(time.time()-t)
