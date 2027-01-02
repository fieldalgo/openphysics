# Added

## English

- `galerkin`, `simcase`: **natural frequencies with links, springs and point masses on ten-node tetrahedra.** `solve_connected_modes_3d` takes a `QuadraticMesh3D`, and a
  `mechanics.modes3d` document takes `element_order: 2` together with `connections`. A motor on a bracket with a thin wall has its first frequency at 410 Hz; linear
  tetrahedra gave 465 to 594 Hz, ten-node ones of 3 mm give 412 Hz. `W-P1-LOCKING` of such a document now advises it. The answers on linear tetrahedra are unchanged, to the bit. See
  [a motor on a bracket](docs/packages/simcase/mechanics_connections3d.md#a-motor-on-a-bracket).

## 한국어

- `galerkin`, `simcase`: **링크, 스프링, 점 질량이 있는 고유진동수를 10절점 사면체에서 풉니다.** `solve_connected_modes_3d`가 `QuadraticMesh3D`를 받고, `mechanics.modes3d` 문서가
  `connections`와 `element_order: 2`를 함께 받습니다. 얇은 벽의 받침에 단 모터의 첫 진동수는 410 Hz인데, 1차 사면체는 465~594 Hz를 냈고 3 mm 10절점 사면체는 412 Hz를
  냅니다. 이런 문서의 `W-P1-LOCKING`이 이제 이것을 권합니다. 1차 사면체의 답은 비트까지 그대로입니다.
  [받침 위의 모터](packages/simcase/mechanics_connections3d.md#받침-위의-모터)를 보십시오.
