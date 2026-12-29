import numpy as np
L=np.loadtxt('tl.txt',dtype=int); np.savetxt('tl_ni.txt',np.array([[x-280 for x in l if x>=280] for l in L]),fmt='%d')
