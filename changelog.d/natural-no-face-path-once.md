# Fixed

## English

- `simcase`: **`joule.steady3d` and `mechanics.thermoelastic3d` print a heat flux or convection name that selects no mesh face with its path once.** A name that passes the reader but holds no face of the mesh, such as `z0` under a void bottom layer on the extrude route, was printed `physics.s.convection.z0: physics.s.convection.z0: selects no mesh face (E-SELECTION-UNKNOWN)`; it now prints `physics.s.convection.z0: selects no mesh face (E-SELECTION-UNKNOWN)`, as `thermal.transient3d` does. The code and the path are unchanged. `mechanics.thermoelastic3d` now takes its heat-condition checks and its face selection from `simcase.thermal3d_natural`; every result it solved is unchanged, and its refusals change only as the fragments of this change list. [Steady heat, then thermal stress, on a 3D component](docs/packages/simcase/mechanics_thermoelastic3d.md).

## 한국어

- `simcase`: **`joule.steady3d`와 `mechanics.thermoelastic3d`가 메시 면을 하나도 고르지 않는 열유속·대류 이름을 경로 한 번으로 출력합니다.** 읽기는 통과하지만 메시 면을 갖지 않는 이름(extrude 경로에서 아래층이 비어 있을 때의 `z0` 등)은 `physics.s.convection.z0: physics.s.convection.z0: selects no mesh face (E-SELECTION-UNKNOWN)`로 출력되었습니다. 이제 `thermal.transient3d`처럼 `physics.s.convection.z0: selects no mesh face (E-SELECTION-UNKNOWN)`로 출력합니다. 코드와 경로는 같습니다. `mechanics.thermoelastic3d`는 이제 열 조건 검사와 면 선택을 `simcase.thermal3d_natural`에서 받습니다. 풀리던 모든 결과는 같으며, 거부는 이 변경의 조각들이 적은 대로만 바뀝니다. [3D 구성 요소의 정상 열 후 열응력](packages/simcase/mechanics_thermoelastic3d.md).
