# Changed

## English

- galerkin: **`solve_species_transport` warns where it was silent.** `CellPecletWarning` reports a largest cell Péclet number above 1 without stabilization. `MissingInitialConcentrationWarning` names species that a transient `initial_concentration` leaves out (they start at 0). The Limits section now also states that zero-order consumption is not stopped at 0, that values are not checked for sign, that `forward_orders` replaces all default orders of its direction, and that reactions act in every region. [Page](docs/packages/galerkin/species_transport.md#limits).

## 한국어

- galerkin: **`solve_species_transport`가 말없이 넘기던 곳에서 경고합니다.** `CellPecletWarning`은 안정화 없이 가장 큰 셀 Péclet 수가 1을 넘을 때 알립니다. `MissingInitialConcentrationWarning`은 과도 `initial_concentration`이 빠뜨린 화학종(0에서 시작)의 이름을 댑니다. 한계 절은 이제 0차 소비를 0에서 멈추지 않는다는 것, 값의 부호를 검사하지 않는다는 것, `forward_orders`가 그 방향의 기본 차수를 모두 대신한다는 것, 반응이 모든 영역에서 일어난다는 것도 적습니다. [문서](packages/galerkin/species_transport.md#한계).
