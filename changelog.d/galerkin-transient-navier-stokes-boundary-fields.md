# Added

## English

- `galerkin`: **The transient Navier–Stokes results report boundary forces and flow rates.** `TransientNavierStokesResult` gains `wall_force_per_depth` `{tag: (S, 2)}` N/m (minus the consistent reactions at each `prescribed_velocity` tag's velocity dofs, at `time[k+1]`, as the 3D `wall_force`) and `volumetric_flow_rate_per_depth` `{tag: (S+1,)}` m²/s; `TransientNavierStokes3DResult` gains `volumetric_flow_rate` `{tag: (S+1,)}` m³/s. No existing field changes. Registered before the code: the 2D force converges at order 3.01 against the exact Taylor–Green traction (gate 1.8), the flow rates at order 4.00 (2D) and 4.01 (3D) against exact fluxes (gate 2.8), and both are exact for a velocity linear in `x`. A dof shared by two tags counts in both. [2D transient Navier–Stokes](docs/packages/galerkin/transient_navier_stokes.md#results).

## 한국어

- `galerkin`: **과도 Navier–Stokes 결과가 경계 힘과 유량을 보고합니다.** `TransientNavierStokesResult`에 `wall_force_per_depth` `{tag: (S, 2)}` N/m(`prescribed_velocity` 태그의 속도 자유도에서 일관 반력에 부호를 바꾼 값, `time[k+1]`, 3D `wall_force`와 같음)와 `volumetric_flow_rate_per_depth` `{tag: (S+1,)}` m²/s가, `TransientNavierStokes3DResult`에 `volumetric_flow_rate` `{tag: (S+1,)}` m³/s가 생겼습니다. 기존 필드는 바뀌지 않습니다. 코드보다 먼저 등록한 기준대로 2D 힘은 정확 Taylor–Green 견인력 대비 차수 3.01(기준 1.8), 유량은 정확 유량 대비 차수 4.00(2D)·4.01(3D)(기준 2.8)로 수렴하고, `x`에 선형인 속도에서는 둘 다 정확합니다. 두 태그가 공유하는 자유도는 둘 다에 들어갑니다. [2D 과도 Navier–Stokes](packages/galerkin/transient_navier_stokes.md#결과).
