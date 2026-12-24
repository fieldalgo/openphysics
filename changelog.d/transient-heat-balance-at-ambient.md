# Fixed

## English

- `galerkin`: **`solve_transient_heat` no longer refuses a body that has cooled to its ambient.** The component heat balance capped its rounding floor at 1e-6 of the net rates, which fall to rounding size at the ambient while the convection term's summands do not; a copper-like square was refused from 1.65e5 s on, in cartesian and axisymmetric coordinates and with a conductivity model. The balance now also accepts an imbalance within 4 eps of the convection term's own summands, the phase-change solve's rule, now shared. An imbalance just above the earlier limit is still refused while heat flows. [Heat accounting](docs/packages/galerkin/transient_heat.md#heat-accounting-and-quadratic-functional).

## 한국어

- `galerkin`: **`solve_transient_heat`가 주변 온도까지 식은 물체를 더 거부하지 않습니다.** 성분 열 균형은 반올림 바닥을 순 열률의 1e-6으로 제한했는데, 주변 온도에서 순 열률은 반올림 크기로 떨어지고 대류 항의 합산 항은 그대로입니다. 구리 같은 정사각형이 직교·축대칭 좌표와 전도율 모델에서 1.65e5 s부터 거부됐습니다. 이제 대류 항 자신의 합산 항의 4 eps 이내인 불균형도 받아들입니다. 상변화 풀이의 규칙을 함께 씁니다. 열이 흐르는 동안 이전 한계를 조금 넘는 불균형은 여전히 거부합니다. [열량 회계](packages/galerkin/transient_heat.md#열량-회계와-이차-functional).
