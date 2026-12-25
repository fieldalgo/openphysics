# Added

## English

- `simcase`: **`factor_counts_estimate(num_nodes, tets, held_nodes)` estimates the factorization of a free elastic system.** For a four-node or ten-node mesh it gives `{"entries", "multiplications", "matrix_entries"}` from the one-unknown-per-node matrix on the same pattern factored with galerkin's ordering: `entries` is `factor_entries_estimate_p2`'s estimate, `multiplications` about the elastic factorization's, `matrix_entries` about the elastic matrix's. Studio's order 1 CAD path choice counts with it in its child process, which before reached an internal function of `simcase.structure3d_p2`; its counts and decisions are unchanged. [Steady heat on a 3D component](docs/packages/simcase/thermal_steady3d.md).

## 한국어

- `simcase`: **`factor_counts_estimate(num_nodes, tets, held_nodes)`가 자유 탄성 계의 인수분해를 어림합니다.** 4절점 또는 10절점 메시에서 같은 무늬의 절점당 미지수 하나인 행렬을 galerkin의 순서로 분해해 `{"entries", "multiplications", "matrix_entries"}`를 줍니다. `entries`는 `factor_entries_estimate_p2`의 어림값이고, `multiplications`는 탄성 인수분해의 곱셈 수, `matrix_entries`는 탄성 행렬의 항 수를 어림합니다. Studio의 1차 CAD 경로 선택은 자식 프로세스에서 이것으로 셉니다. 전에는 `simcase.structure3d_p2`의 내부 함수에 닿았으며, 셈과 결정은 그대로입니다. [3D 구성 요소의 정상 열](packages/simcase/thermal_steady3d.md).
