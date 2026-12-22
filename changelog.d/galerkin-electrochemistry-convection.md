# Added

## English

- `galerkin`: **convection by a given velocity** in `galerkin.electrochemistry`.
  - **The model.** `advection_velocity` carries every species: N_i gains c_i u. It is a callback at the nodes or nodal values, and the P1 interpolant is used either way. The weak form is conservative, and `outflow_boundaries` lets c u·n leave. There is no stabilisation: accuracy is claimed for cell Péclet numbers ≤ 1 (longest edge).
  - **New results.** `maximum_cell_peclet_number`, and the discrete ∫∇·u as `volumetric_flow_rate_per_depth`.
  - **Validation.** Six cases were registered before the code; an amendment, also before the code, moved the Lévêque case to an insulated wall upstream at Pe_L = 1e4. Results:
    - the 1D through-flow profile and flux, orders 2.09 and 2.00;
    - a 2D manufactured case with three ions in a swirl, orders 2.00;
    - the Lévêque mean flux, within 4.1e-3;
    - conservation per step, 1.8e-15;
    - a galerkin Navier–Stokes Poiseuille velocity against the analytic one, 1.4e-13.
    - The five injected faults were all caught.
  - **Registered, not met.** CV1's exact monotone gate at Pe = 50 on the finest level: one node is 1.2e-13 above the bulk concentration, from rounding of the assembled entries. The test prints it and asserts only a post hoc ceiling of 1e-12, which is not the registered gate.

  `physmat` adds `cell_peclet_number` (with the `maximum_` statistic). [2D electrochemical current distributions](docs/packages/galerkin/electrochemistry.md).

## 한국어

- `galerkin`: `galerkin.electrochemistry`의 **주어진 속도에 의한 대류**.
  - **모형.** `advection_velocity`가 모든 화학종을 실어 갑니다: N_i에 c_i u가 더해집니다. 절점에서 계산하는 콜백이나 절점 값으로 주며, 어느 쪽이든 P1 보간을 씁니다. 약형식은 보존형이고, `outflow_boundaries`에서 c u·n이 나갑니다. 안정화는 없으며, 셀 Péclet 수(가장 긴 변) ≤ 1에서 정확도를 주장합니다.
  - **새 결과.** `maximum_cell_peclet_number`, 그리고 `volumetric_flow_rate_per_depth`로 이산 ∫∇·u를 보고합니다.
  - **검증.** 여섯 사례를 코드보다 먼저 등록했습니다. 역시 코드보다 먼저 쓴 개정이 Lévêque 사례를 Pe_L = 1e4, 상류 절연 벽으로 옮겼습니다. 결과:
    - 1D 관통 흐름 분포와 플럭스, 차수 2.09, 2.00;
    - 소용돌이 속 이온 셋의 2D 제조해, 차수 2.00;
    - Lévêque 평균 플럭스, 4.1e-3 이내;
    - 단계별 보존, 1.8e-15;
    - galerkin Navier–Stokes의 Poiseuille 속도 대 해석 속도, 1.4e-13.
    - 주입한 결함 다섯 개는 모두 잡혔습니다.
  - **등록, 미충족.** Pe = 50의 가장 촘촘한 단계에서 CV1의 정확한 단조성 기준: 한 절점이 bulk 농도보다 1.2e-13 높으며, 조립한 성분의 반올림 때문입니다. 시험은 그 값을 출력하고 사후에 정한 1e-12 상한만 확인하며, 이 상한은 등록 기준이 아닙니다.

  `physmat`에 `cell_peclet_number`(`maximum_` 통계 포함)를 더합니다. [2D 전기화학 전류 분포](packages/galerkin/electrochemistry.md).
