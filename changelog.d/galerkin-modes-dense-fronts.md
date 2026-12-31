# Changed

## English

- `galerkin`: the search of the 3D natural-frequency solve (`solve_structural_modes_3d` and the solves that share
  it) factors the stiffness of a solid with a large cross-section by dense fronts, the Cholesky factor of
  `core.cholesky` in the nested-dissection order it used before, which holds about half of SuperLU's factor and
  works at the speed of dense products. That factor is judged by the old one's test (its condition estimate and pivots,
  `clearly_regular`); where it is refused, the search goes on as before. Below the
  dissection threshold nothing changes. Frequencies move within ten times their rounding estimate.
  The count of the modes a search may have missed, the inertia of K - cut M, is taken on the same fronts with a
  symmetric indefinite factor (`core.cholesky.IndefiniteFactor`: LAPACK's Bunch-Kaufman pivots within each front),
  with the checks it had; where that factor is refused, SuperLU counts as before. On parts of 108,000 to 165,000
  unknowns the solve holds about half the memory it held. The second search, for a body on which the plain search
  fails, factors on the same fronts where the cross-section is large and that factor passes the same test, and keeps its
  reverse Cuthill-McKee order otherwise: an imported part of 143,121 unknowns at element order 1 that went past 12.8 GB now takes about 1.5 GB.
  A stiffness whose stored pattern is not symmetric (an entry below rounding dropped on one side) is factored on
  the union of its pattern and its transpose, and any refusal of the pattern takes the route used before.
- `galerkin`: `tests/galerkin/modes_dense_fronts_compare.py` compares the 3D natural-frequency solve
  (`solve_structural_modes_3d`) of two source trees, one solve per process under a resident-memory limit, against
  criteria fixed before any result: answers bit for bit below the dissection threshold, frequencies within ten times
  their rounding estimate and shapes within 1e-8 above it, and the memory and time of the large parts. See [the
  structural modes page](docs/packages/galerkin/structural_modes3d.md).

## 한국어

- `galerkin`: 3D 고유 진동수 풀이(`solve_structural_modes_3d`와 그것을 함께 쓰는 풀이)의 탐색은 단면이 큰 고체의
  강성을 dense front로, 곧 전과 같은 중첩 분할 순서에서 `core.cholesky`의 Cholesky 인수로 분해합니다. 이 인수는
  SuperLU 인수의 절반쯤을 담고 dense 곱의 속도로 계산합니다. 그 인수는 전의 인수와 같은 검사(조건수 추정과 피벗,
  `clearly_regular`)로 판단하며, 거절되면 탐색은 전처럼 이어집니다. 분할 문턱
  아래에서는 바뀌는 것이 없습니다. 진동수는 반올림 추정의 10배 안에서 움직입니다.
  탐색이 놓쳤을 수 있는 모드의 개수, 곧 K - cut M의 관성은 같은 front에서 대칭 부정 인수
  (`core.cholesky.IndefiniteFactor`: front마다 LAPACK의 Bunch-Kaufman 피벗)로 세며, 검사는 전과 같습니다. 그 인수가
  거절되면 SuperLU가 전처럼 셉니다. 미지수 108,000~165,000개 부품에서 풀이는 전에 쓰던 메모리의 절반쯤을 씁니다.
  평범한 탐색이 실패하는 물체를 위한 두 번째 탐색은 단면이 크고 그 인수가 같은 검사를 통과하면 같은 front에서
  분해하고, 그 밖에는 역 Cuthill-McKee 순서를 그대로 씁니다. 12.8 GB를 넘기던 1차 요소 미지수 143,121개의 가져온
  부품이 이제 1.5 GB쯤으로 풀립니다.
  저장된 패턴이 대칭이 아닌 강성(반올림 아래 항이 한쪽에서만 빠진 경우)은 패턴과 그 전치의 합집합에서 분해하며, 패턴이
  거절되면 어느 경우든 전에 쓰던 경로로 갑니다.
- `galerkin`: `tests/galerkin/modes_dense_fronts_compare.py`는 두 소스 트리의 3D 고유 진동수 풀이
  (`solve_structural_modes_3d`)를 견줍니다. 상주 메모리 한도 아래 프로세스마다 풀이 하나를 하며, 결과 전에 정한 기준으로
  봅니다. 분할 문턱 아래에서는 답이 비트 단위로 같고, 그 위에서는 진동수가 반올림 추정의 10배 안, 모양이 1e-8 안이며,
  큰 부품의 메모리와 시간을 봅니다. [구조 모드 쪽](packages/galerkin/structural_modes3d.md)을 보십시오.
