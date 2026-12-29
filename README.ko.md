# U₄(3).2₁, U₄(3).2₂, U₄(3).2₃의 덮개수

계산, 코드, 문서 작성에 AI Assistant를 사용함 (2026-12-28). 영어판: [README.md](README.md).

σ(G)는 G를 진부분군의 합집합으로 나타낼 때 필요한 진부분군의 최소 개수입니다. Garonzi–Kappe–Swartz, *On integers that are covering numbers of groups* ([arXiv 1805.09047](https://arxiv.org/abs/1805.09047), 명제 A.2 (vi)~(viii)과 표 11)는 U₄(3) = PSU(4,3)을 위수 2 외부 자기동형으로 확장한 세 군을 구간으로만 남겼습니다. 2026-12-28 검색에서 이후 결과는 찾지 못했고, [Epstein (arXiv 2007.12208)](https://arxiv.org/abs/2007.12208)은 이 군들을 다루지 않습니다.

## 결과

| GKS A.2 | 군 | GAP | 기존 | 여기서 |
|---|---|---|---|---|
| (vi) | U₄(3).2₁ | `PrimitiveGroup(112,3)` | 256 ≤ σ ≤ 554 | **340 ≤ σ ≤ 361** |
| (vii) | U₄(3).2₂ | `PrimitiveGroup(112,2)` | 239 ≤ σ ≤ 365 | **σ = 344** |
| (viii) | U₄(3).2₃ | `PrimitiveGroup(112,4)` | 412 ≤ σ ≤ 554 | **σ = 550** |

상한은 명시적 덮개입니다(socle U₄(3)과 정규가 아닌 극대 부분군 360개, 343개, 549개). GAP에서 원소를 모두 나열해 확인합니다. 하한은 G로 대칭화한 3차 모멘트 반정치 완화에, 켤레류별로 고른 부분군 개수를 정확히 고정하는 조건과 몇 가지 세기 보조정리를 더한 것입니다. 증명서는 부동소수로 찾고, `code/verify.py`가 정수와 분수만으로 검증합니다. 이 묶음의 이전 판 하한은 333, 317, 484였습니다.

U₄(3).2₁의 정확값은 아직 열려 있습니다. PROOF.ko.md 마지막 절에서 에르미트 곡면 H(3,9)에 관한 물음 하나로 줄였습니다. 심사받지 않은 결과입니다.

## 확인 방법

```
sh code/verify_all.sh    # 하한 전체의 정확 검증 (numpy, scipy)
sh code/check_all.sh     # GAP: 군, 극대 부분군, 세 덮개 (각 몇 분, 약 8 GB)
```

`verify.py`는 군마다 `ALL CHECKS PASSED`로, GAP은 `COVER CHECK true`로 끝나야 합니다. U₄(3).2₂와 U₄(3).2₃는 나눠 돌릴 수 있습니다. 인자 `i k`를 덧붙이면 i번부터 k개마다 하나씩 증명서를 확인합니다(i = 0 … k−1). Python 3.13(numpy, scipy)과 GAP(primgrp, ctbllib)으로 확인했습니다. `code/sanity.py`는 구체적인 부분군 모임으로 부등식을 점검하는 프로그램이고 증명의 일부가 아닙니다.

믿어야 하는 것: GAP이 계산한 세 군의 극대 부분군과 `code/export.g`가 만든 `data/2_x/rep.txt`(그 생성원이 G의 작용을 정의함은 `check.g`가 확인).

## 파일

- `PROOF.md`, `PROOF.ko.md`: 논증.
- `code/model.py`: 완화(모멘트와 유효 부등식, 정확 산술). `code/cases.py`: 경우 나누기와 세기 부등식. `code/verify.py`: 정확 검증. `code/certio.py`, `code/make_ref.py`: 증명서 형식.
- `code/export.g`: `rep.txt`를 만듦. GAP 방법이 무작위라 증명서와 덮개는 함께 든 파일에 맞춰져 있음. `code/check.g`: GAP 확인.
- `data/2_x/`: `rep.txt`, `cover.txt`(덮개를 점 번호로), `certificates.gz`.
- `logs/`: 실행 기록.
- `explore/`: 증명에 쓰지 않은 자료. 풀이 프로그램, 탐색 트리, 국소 탐색, U₄(3).2₁의 남은 부분 실험.
