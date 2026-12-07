# Added

## English

- `galerkin`: **quadratic (P2) magnetostatics.** `solve_magnetostatics(..., element_order=2, curved_edges=None)` and `inductance_matrix(..., element_order=2)` solve the planar `A_z` and axisymmetric `A_phi` with quadratic elements for linear media, on the P2 space and isoparametric curved edges of P2 electrostatics. The axisymmetric `int phi_i phi_j / r` is exact at the axis (closed forms) and exact along rays elsewhere. The pre-registered cases converge at order 4 in energy, 3 in L2 and 2 in H1 (planar and axisymmetric manufactured solutions, the long solenoid with a μr = 1000 core), and the layered slab and the uniform-field patch are exact. The coax with a polygonal circular interface stays geometry-limited (order 2, reported). [2D magnetostatics](docs/packages/galerkin/magnetostatics.md#quadratic-p2-elements).

## 한국어

- `galerkin`: **2차(P2) 정자기.** `solve_magnetostatics(..., element_order=2, curved_edges=None)`와 `inductance_matrix(..., element_order=2)`가 선형 매질의 평면 `A_z`와 축대칭 `A_phi`를 2차 요소로 풉니다. 공간과 등매개 곡변은 P2 정전기의 것을 씁니다. 축대칭 `int phi_i phi_j / r`는 축에서 닫힌 꼴로, 그 밖에서는 반직선을 따라 정확합니다. 사전 등록 사례(평면·축대칭 제조해, 심이 μr = 1000인 긴 솔레노이드)는 에너지 4차, L2 3차, H1 2차로 수렴하고, 층 슬래브와 균일 자기장 패치는 정확합니다. 원형 계면이 다각형인 동축은 기하 오차에 묶여 차수 2입니다(보고 전용). [2D 정자기](packages/galerkin/magnetostatics.md#2차p2-요소).
