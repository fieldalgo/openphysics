# Fixed

## English

- galerkin, simcase: **species conditions on a side and on a selection that lies on it no longer count twice.** Two names on the same mesh edges may not both give one species a condition, nor both carry surface reactions. `species.transport2d` refuses the second name at its path after meshing; the engine raises a `ValueError`. Advective inflows and `W-INFLOW-NO-INLET` count each boundary edge once, so an unused selection on a side no longer doubles the inflow or raises a false warning. [Page](docs/packages/simcase/species_transport2d.md).

## 한국어

- galerkin, simcase: **변과 그 위에 놓인 선택에 준 화학종 조건을 더 이상 두 번 세지 않습니다.** 같은 격자 변에 놓인 두 이름은 한 화학종에 둘 다 조건을 주거나 둘 다 표면 반응을 가질 수 없습니다. `species.transport2d`는 격자 뒤 두 번째 이름을 그 경로에서 거부하고, 엔진은 `ValueError`를 냅니다. 이류 유입과 `W-INFLOW-NO-INLET`은 경계 변마다 한 번만 세므로, 변 위의 쓰지 않는 선택이 유입을 두 배로 만들거나 잘못된 경고를 내지 않습니다. [문서](packages/simcase/species_transport2d.md).
