# Added

## English

- `galerkin`: **a transient conjugate heat result gives the heat that leaves with the flow, and the reactions at its output times.** `exterior_enthalpy_outflow_rate_per_depth` is the net `int rho_c T u . n` through the exterior per step, by the steady engine's quadrature, averaged with the step balance's own weights; `exterior_enthalpy_outflow_heat_per_depth` is its run total. `advective_heat_rate_per_depth` stays the operator's `int rho_c u . grad T`, which equals it only for a divergence-free flow. `reaction_heat_rate_at_output` gives the heat of each prescribed dof over the step that ends at each output time. Settled, both equal the steady engine's to 1e-6. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md).

## 한국어

- `galerkin`: **과도 공액 열전달 결과가 유동과 함께 나가는 열과 출력 시각의 반력을 줍니다.** `exterior_enthalpy_outflow_rate_per_depth`는 단계마다 바깥으로 나가는 순 `int rho_c T u . n`이며, 정상 엔진의 구적으로 구하고 단계 수지의 가중치로 평균합니다. `exterior_enthalpy_outflow_heat_per_depth`는 그 실행 합입니다. `advective_heat_rate_per_depth`는 연산자의 `int rho_c u . grad T` 그대로이며, 발산이 없는 유동에서만 앞의 것과 같습니다. `reaction_heat_rate_at_output`은 각 출력 시각에서 끝나는 단계 동안 지정 자유도마다 넣는 열입니다. 정상 상태에서 둘 다 정상 엔진과 1e-6까지 같습니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md).
