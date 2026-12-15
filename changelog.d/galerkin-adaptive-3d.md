# Added

## English

- `galerkin`: adaptive 3D steady heat. `galerkin.adaptive3d.solve_steady_heat_adaptive_3d` solves on P1 tetrahedra, estimates each tetrahedron's error with a residual estimator, marks with Dörfler's rule and refines by newest-vertex bisection with a conforming closure, until a relative tolerance or a node or iteration limit; `kuhn_mesh` builds the Kuhn initial meshes it needs (unions of grid cubes; other meshes are refused by name). Checked by a patch test, conformity and shape invariants on every refined mesh, bitwise repeatability and stored scikit-fem 12.0.2 values on the Fichera domain (same solution and estimator terms to 4.6e-15). [Usage and validation](docs/packages/galerkin/adaptive3d.md).

## 한국어

- `galerkin`: 3D 적응 정상 열. `galerkin.adaptive3d.solve_steady_heat_adaptive_3d`는 P1 사면체에서 풀고, 잔차 추정기로 사면체마다 오차를 추정해 Dörfler 규칙으로 표시한 뒤 순응 닫기를 갖춘 newest-vertex bisection으로 세분하기를 상대 허용치나 노드·반복 한도까지 되풀이합니다. `kuhn_mesh`는 이에 필요한 Kuhn 초기 메시(격자 정육면체 합집합)를 만들며, 다른 메시는 이름을 밝혀 거절합니다. 패치 시험, 세분된 모든 메시의 순응·모양 불변량, 비트 단위 반복 재현, 피케라 영역의 scikit-fem 12.0.2 저장값(같은 해와 추정 항, 4.6e-15)으로 확인했습니다. [사용법과 검증](packages/galerkin/adaptive3d.md).
