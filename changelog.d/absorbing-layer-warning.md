# Added

## English

- `galerkin`: **3D Maxwell solves say when the absorbing layer has too few cells.** `solve_edge_current_3d` and the order-1 solvers of `galerkin.maxwell3d` issue an `AbsorbingLayerWarning` when a perfectly matched layer has fewer than about 6 cells through its thickness, counted by its largest ones, so a graded layer with one thick outer cell is reported too. With three, a sphere's scattering cross-section was off by 14 % and a dipole's input power by 7.6 % without a word. The radiated-field page has a Limits section with the measured errors. Results are unchanged. [Radiated fields](docs/packages/galerkin/radiation3d.md#limits).

## 한국어

- `galerkin`: **3D Maxwell 풀이가 흡수층의 셀이 모자랄 때 알립니다.** 완전 정합층의 두께 방향 셀이 가장 큰 셀로 세어 약 6개보다 적으면(바깥 셀 하나만 두꺼운 층도 포함) `solve_edge_current_3d`와 `galerkin.maxwell3d`의 1차 풀이가 `AbsorbingLayerWarning`을 냅니다. 셀이 세 개일 때 구의 산란 단면적이 14 %, 쌍극자의 입력 전력이 7.6 % 틀려도 아무 말이 없었습니다. 방사장 페이지에 측정한 오차를 담은 한계 절이 생겼습니다. 결과는 바뀌지 않습니다. [방사장](packages/galerkin/radiation3d.md#한계).
