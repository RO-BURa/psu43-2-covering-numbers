from tau1b import *
import sys,io,contextlib
k=int(sys.argv[1])
for u in range(32+k,113,4):
    with contextlib.redirect_stdout(io.StringIO()): v=P.solve(extra=fixcount([0],112-u))
    print(u,v,flush=True)
