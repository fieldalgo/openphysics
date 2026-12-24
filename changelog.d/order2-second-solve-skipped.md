# Changed

## English

- `galerkin`, Studio CAD: **a second-order elastic solve by iteration no longer solves an imbalance that is already negligible** (at most 1e-13 of the load). Chip packages and parts loaded by heat take about half to a third of the time, and a package whose second solve used to be refused is no longer factored. The checks on a result keep their numbers, but there is one fewer: an error that moves a loosely held body almost as a whole may stay unseen up to 3e-8 of the largest displacement. In normal solves displacements moved by at most 2e-10. `Elasticity3DResult.refinement` says whether it was skipped. [Elasticity](docs/packages/galerkin/elasticity3d.md#the-second-solve-of-a-ten-node-call-refinement).

## 한국어

- `galerkin`, Studio CAD: **2차 탄성을 반복으로 풀 때, 이미 무시할 만한 불균형(하중의 1e-13 이하)은 더 풀지 않습니다.** 칩 패키지와 열 하중을 받는 부품의 시간이 절반에서 3분의 1로 줄고, 둘째 풀이가 거절되던 패키지는 더 이상 인수분해로 넘어가지 않습니다. 결과에 대한 검사의 숫자는 그대로지만 확인이 한 번 줄어듭니다. 느슨하게 붙든 물체를 거의 통째로 움직이는 오류는 최대 변위의 3e-8까지 드러나지 않을 수 있습니다. 정상으로 도는 풀이에서 변위는 최댓값의 2e-10 이하로 달라졌습니다. 건너뛰었는지는 `Elasticity3DResult.refinement`가 알려 줍니다. [탄성](packages/galerkin/elasticity3d.md#10절점-풀이의-둘째-풀이-refinement).
