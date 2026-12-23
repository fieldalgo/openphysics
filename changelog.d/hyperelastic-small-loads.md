# Fixed

## English

- `galerkin`, `simcase`: **hyperelastic solids take small loads.** The own weight of a 1 m steel cantilever or an end displacement of 1e-6 m was refused as not converging, because the stress lost small strains to rounding. The Neo-Hookean, Mooney–Rivlin and Ogden laws are now evaluated from `F - I`; tolerances are unchanged and results of the existing tests move by at most 4.2e-11. [Hyperelastic solids](docs/packages/galerkin/hyperelasticity3d.md#formulation).

## 한국어

- `galerkin`, `simcase`: **초탄성 고체가 작은 하중을 풉니다.** 응력이 작은 변형률을 반올림으로 잃어, 1 m 강철 외팔보의 자중이나 끝 변위 1e-6 m를 수렴하지 않는다며 거부했습니다. 이제 Neo-Hookean, Mooney–Rivlin, Ogden 식을 `F - I`로 셈합니다. 허용 오차는 그대로이고, 기존 시험의 결과는 많아야 4.2e-11 바뀝니다. [초탄성 고체](packages/galerkin/hyperelasticity3d.md#정식화).
