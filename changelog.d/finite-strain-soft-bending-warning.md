# Added

## English

- `galerkin`: **`solve_finite_strain_j2_plasticity_3d` warns when its default element is too soft in bending.** With the mean dilatation and fewer than three ten-node tetrahedra across the thickness, a cantilever deflects up to 72 % too much with one element and 8 % with two. `SoftBendingWarning` says so and what to do; the default and the results are unchanged. [Limits](docs/packages/galerkin/finite_strain_plasticity3d.md#limits).

## 한국어

- `galerkin`: **`solve_finite_strain_j2_plasticity_3d`의 기본 요소가 굽힘에서 너무 무르면 경고합니다.** 평균 팽창을 켜고 두께 방향 10절점 사면체가 셋보다 적으면, 외팔보의 처짐이 요소 하나에서 최대 72 %, 둘에서 8 % 크게 나옵니다. `SoftBendingWarning`이 이 사실과 할 일을 알리며, 기본값과 결과는 그대로입니다. [한계](packages/galerkin/finite_strain_plasticity3d.md#한계).
