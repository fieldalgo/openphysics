# Fixed

## English

- `galerkin`: **`solve_transient_heat` no longer refuses a body that has cooled to its ambient.** The component heat balance capped its rounding floor at 1e-6 of the net rates, which fall to rounding size at the ambient while the convection term's summands do not; and the step's refinement kept its first solve, with a uniform error equal to the whole throughput, when its refinement scored the same. Bodies of steel, aluminium, copper, silicon and a casting were refused after some 30 to 50 time constants, in cartesian and axisymmetric coordinates and with a conductivity model. The balance now also accepts an imbalance within 4 eps of the convection term's own summands, the phase-change solve's rule, now shared, and the refinement breaks equal scores by the free residual. An imbalance just above the earlier limit is still refused while heat flows; a loss of up to about 8 eps of the starting difference from the ambient, in body temperature per step, passes unseen. [Heat accounting](docs/packages/galerkin/transient_heat.md#heat-accounting-and-quadratic-functional).

## 한국어

- `galerkin`: **`solve_transient_heat`가 주변 온도까지 식은 물체를 더 거부하지 않습니다.** 성분 열 균형은 반올림 바닥을 순 열률의 1e-6으로 제한했는데, 주변 온도에서 순 열률은 반올림 크기로 떨어지고 대류 항의 합산 항은 그대로입니다. 또 단계의 보정은 점수가 같으면 첫 풀이를 남겼는데, 그 풀이는 전체 열률만큼의 균일한 오차를 지녔습니다. 강철, 알루미늄, 구리, 실리콘, 주물이 직교·축대칭 좌표와 전도율 모델에서 30에서 50 시간 상수 뒤에 거부됐습니다. 이제 대류 항 자신의 합산 항의 4 eps 이내인 불균형도 받아들이고(상변화 풀이의 규칙을 함께 씀), 보정은 같은 점수를 자유 잔차로 가릅니다. 열이 흐르는 동안 이전 한계를 조금 넘는 불균형은 여전히 거부하며, 단계마다 물체 온도로 주위와의 시작 차의 약 8 eps까지의 손실은 보이지 않고 지나갑니다. [열량 회계](packages/galerkin/transient_heat.md#열량-회계와-이차-functional).
