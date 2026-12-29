Exploration (floating point; NOT part of the proof). 2026-12-28. The scripts were run in one working directory and contain
absolute paths of that machine; they are kept as a record.

solver/     sdp3.py  symmetrised relaxation with third moments for a covering problem; bb.py  solver with boxes for the numbers
            of chosen members (lazy cuts); bnb.py  branch and bound over boxes; ex23.py, ex22x.py  counting inequalities;
            make_cert.py  turns a solution into an exact certificate; runc*.py  one run per group. (cvxpy, clarabel, scipy)
trees/      the leaves of the branch and bound runs
open_2_1/   work on the open part of U4(3).2_1 (tangent lines of H(3,9)):
            tau1*.py, t1r.py: rows of order 10, value > 107 for all tested numbers of lines; o14.py: rows of order 14, value > 161.6 for
            60, 90 and 110 members U3(3); mt.py: tangent lines, exact counts: >= 68; p4*.py: partial fourth moments
            (72 non-isotropic points: 72.19, so 72.19 is the bound for that count); sa.cpp: local search, best 90 in
            every run (90 isotropic allowed, 91 without isotropic points); q2.py: q = 2, optimum 13 (proved by CP-SAT)
earlier/    the previous version of this package (bounds 333, 317, 484): its proof, code and certificates
