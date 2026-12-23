# Changed

## English

- `galerkin`: **The strong-inversion limit of the 2D drift–diffusion solver names its cause.** Strong inversion beyond the gate voltages reached is not solved. The hole-continuity rows in the depletion region are ill-conditioned beyond double precision (componentwise backward error 4e3 to 1.4e4 eps, not reduced by iterative refinement). A registered stopping rule with refinement and a line search was not met. The solver is unchanged. [Limits](docs/packages/galerkin/semiconductor.md#limits).

## 한국어

- `galerkin`: **2D drift–diffusion 해석기의 강한 반전 한계에 원인을 적습니다.** 도달한 게이트 전압을 넘는 강한 반전은 풀지 못합니다. 공핍 영역의 정공 연속 행은 조건수가 배정밀도를 넘습니다(성분별 역오차 4e3–1.4e4 eps, 반복 개선으로 줄지 않음). 반복 개선과 선 탐색을 갖춘 멈춤 규칙을 등록했으나 충족하지 못했습니다. 해석기는 바뀌지 않습니다. [한계](packages/galerkin/semiconductor.md#한계).
