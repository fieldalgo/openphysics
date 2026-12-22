# Added

## English

- refsol: **closed forms for diluted species with reactions.** `refsol.reacting_species` holds references for grading a transport solver with reactions:
  - the Danckwerts axial-dispersion reactor with a first-order reaction;
  - Thiele effectiveness factors for a slab and a cylinder;
  - first-order linear networks in a slab;
  - the Fisher–KPP front speed and position to three terms (Bramson; Ebert and van Saarloos);
  - Taylor–Aris dispersion between plates;
  - a rotating, diffusing Gaussian;
  - a steep outflow layer.

  Each is checked against SciPy's `solve_bvp` and `quad`, SymPy or an exact integral. The quantity registry adds `first_order_rate_constant` (1/s). [Page](docs/packages/galerkin-refsol/reacting_species.md).

## 한국어

- refsol: **반응이 있는 희석 화학종의 닫힌 꼴을 추가했습니다.** `refsol.reacting_species`에는 반응이 있는 수송 솔버를 판정하는 레퍼런스가 들어 있습니다.
  - 1차 반응의 Danckwerts 축 분산 반응기;
  - 평판·원기둥의 Thiele 효율 인자;
  - 평판 속 1차 선형 반응망;
  - 세 항까지의 Fisher–KPP 전선 속도와 위치(Bramson; Ebert, van Saarloos);
  - 평판 사이 Taylor–Aris 분산;
  - 돌면서 확산하는 가우스;
  - 가파른 유출 경계층.

  각각 SciPy `solve_bvp`·`quad`, SymPy 또는 정확한 적분과 대조했습니다. 물리량 레지스트리에 `first_order_rate_constant`(1/s)를 더했습니다. [문서](packages/galerkin-refsol/reacting_species.md).
