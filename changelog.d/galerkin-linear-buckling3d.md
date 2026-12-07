# Added

## English

- `galerkin`: **Linear buckling of 3D solids.** The new public module `galerkin.linear_buckling3d` gives `solve_linear_buckling_3d`, the smallest positive load factors and modes of linear (eigenvalue) buckling for the loads, supports and prescribed displacements of `solve_elasticity_3d`, on P1 or straight P2 tetrahedra. The geometric stiffness of the static prebuckling stress is integrated exactly; the result carries the prebuckling solution, so a displacement-controlled load factor refers to its reactions. `physmat` registers `buckling_load_factor` and `buckling_mode`. Validated against Euler columns with Engesser's shear correction and Bryan's simply supported plate; the registered clauses that are not met are listed in the page. [Linear buckling](docs/packages/galerkin/linear_buckling3d.md).

## 한국어

- `galerkin`: **3D 고체의 선형 좌굴.** 새 공개 모듈 `galerkin.linear_buckling3d`의 `solve_linear_buckling_3d`는 `solve_elasticity_3d`의 하중·지지·고정 변위에 대한 선형(고유치) 좌굴의 가장 작은 양의 하중 배수와 모드를 P1 또는 곧은 P2 사면체에서 줍니다. 정적 좌굴 전 응력의 기하 강성은 정확히 적분하고, 결과에 좌굴 전 해를 담으므로 변위 제어의 하중 배수는 그 반력을 기준으로 합니다. `physmat`은 `buckling_load_factor`와 `buckling_mode`를 등록합니다. Engesser 전단 보정을 쓴 Euler 기둥과 Bryan의 단순 지지 판으로 검증했고, 충족하지 못한 등록 조항은 문서에 적었습니다. [선형 좌굴](packages/galerkin/linear_buckling3d.md).
