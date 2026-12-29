# Covering numbers of U₄(3).2₁, U₄(3).2₂ and U₄(3).2₃

Calculations, code and writing were done with the help of AI Assistant (2026-12-28). Korean version: [README.ko.md](README.ko.md).

σ(G) is the least number of proper subgroups whose union is G. Garonzi, Kappe and Swartz, *On integers that are covering numbers of groups* ([arXiv 1805.09047](https://arxiv.org/abs/1805.09047), Proposition A.2 (vi)–(viii) and Table 11) left the three extensions of U₄(3) = PSU(4,3) by an outer automorphism of order 2 open. Web searches on 2026-12-28 found no later result; [Epstein (arXiv 2007.12208)](https://arxiv.org/abs/2007.12208) does not treat them.

## Result

| GKS A.2 | group | GAP | published | here |
|---|---|---|---|---|
| (vi) | U₄(3).2₁ | `PrimitiveGroup(112,3)` | 256 ≤ σ ≤ 554 | **340 ≤ σ ≤ 361** |
| (vii) | U₄(3).2₂ | `PrimitiveGroup(112,2)` | 239 ≤ σ ≤ 365 | **σ = 344** |
| (viii) | U₄(3).2₃ | `PrimitiveGroup(112,4)` | 412 ≤ σ ≤ 554 | **σ = 550** |

Upper bounds: explicit covers (the socle U₄(3) plus 360, 343 or 549 non-normal maximal subgroups), checked in GAP element by element. Lower bounds: a semidefinite relaxation with third moments, symmetrised over G, strengthened by exact numbers of chosen subgroups per class and by a few counting lemmas. The computer finds the certificates in floating point; `code/verify.py` checks them with integers and fractions only. An earlier version of this package had 333, 317 and 484 as lower bounds.

The exact value for U₄(3).2₁ is still open. PROOF.md, last section, reduces it to one question about the Hermitian surface H(3,9). The results have not been refereed.

## How to check

```
sh code/verify_all.sh    # exact check of all lower bounds (numpy, scipy)
sh code/check_all.sh     # GAP: groups, maximal subgroups, the three covers (minutes each, about 8 GB)
```

`verify.py` must end with `ALL CHECKS PASSED` for each group and GAP with `COVER CHECK true`. For U₄(3).2₂ and U₄(3).2₃ the work can be split: extra arguments `i k` check every k-th certificate starting with number i (i = 0 … k−1). Tested with Python 3.13 (numpy, scipy) and GAP (packages primgrp, ctbllib). `code/sanity.py` tests the inequalities on concrete families of subgroups; it is not part of the proof.

What is trusted: GAP's maximal subgroups of the three groups and the data in `data/2_x/rep.txt` written by `code/export.g` (`check.g` confirms that its generators define an action of G).

## Files

- `PROOF.md`, `PROOF.ko.md`: the argument.
- `code/model.py`: the relaxation (moments and valid inequalities, exact). `code/cases.py`: case distinctions and counting inequalities. `code/verify.py`: exact verification. `code/certio.py`, `code/make_ref.py`: certificate format.
- `code/export.g`: writes `rep.txt`; GAP's methods are randomised, so the certificates and covers belong to the shipped files. `code/check.g`: GAP checks.
- `data/2_x/`: `rep.txt`, `cover.txt` (members of the cover as point numbers), `certificates.gz`.
- `logs/`: output of the runs.
- `explore/`: not part of the proof. The solver, the search trees, local search and experiments on the open part of U₄(3).2₁.
