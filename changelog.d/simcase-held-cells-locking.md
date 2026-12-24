# Fixed

## English

- `simcase`, `galerkin`: **a solid with one layer of linear cells between two held faces is told that its mesh cannot be judged.** Every node of such cells is held, so their stress is uniform however wrong it is (up to 98 % in our samples), and `W-P1-LOCKING` was silent. It now asks for at least 4 cells between the held faces. `galerkin.stress_recovery.linear_cell_stiffness` takes `held_nodes` and returns `held_share`. The numbers are unchanged. [Too stiff linear cells](docs/packages/galerkin/stress_recovery.md#in-documents).

## 한국어

- `simcase`, `galerkin`: **붙든 두 면 사이에 1차 셀이 한 층뿐인 물체는 메시를 판단할 수 없다고 알립니다.** 그런 셀은 모든 절점이 고정되어 아무리 틀려도(표본에서 최대 98 %) 응력이 고르고, `W-P1-LOCKING`이 조용했습니다. 이제 붙든 면 사이에 셀을 4개 이상 두라고 합니다. `galerkin.stress_recovery.linear_cell_stiffness`가 `held_nodes`를 받고 `held_share`를 돌려줍니다. 값은 그대로입니다. [너무 뻣뻣한 1차 셀](packages/galerkin/stress_recovery.md#문서에서).
