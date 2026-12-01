# Changed

## English

- `simcase`: **The natural boundary conditions of the 3D heat kinds have one implementation.** `thermal.transient3d` takes its heat flux and convection names from `simcase.thermal3d_natural`: the faces a name selects, the checks in one order (a name that selects no mesh face, a name on faces a fixed temperature holds, two names sharing a face) and the re-tag. The move itself changes none of the kind's answers: every result of its tests is byte-identical, and so are its refusals. Two fixes in the same module then change which name two of its refusals give; they are listed on their own. [Transient 3D heat](docs/packages/simcase/thermal_transient3d.md#keys).

## 한국어

- `simcase`: **3D 열 종류의 자연 경계 조건을 한 구현이 맡습니다.** `thermal.transient3d`는 열유속과 대류 이름을 `simcase.thermal3d_natural`에서 받습니다. 이름이 고르는 면, 한 순서로 하는 검사(메시 면을 고르지 않는 이름, 고정 온도가 가진 면의 이름, 면을 공유하는 두 이름), 다시 붙이는 태그가 거기 있습니다. 옮기는 일 자체는 종류의 답을 하나도 바꾸지 않습니다. 시험의 모든 결과가 바이트 단위로 같고, 거부도 같습니다. 그 뒤 같은 모듈의 두 수정이 거부 두 가지가 대는 이름을 바꾸며, 이는 따로 적습니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#키).
