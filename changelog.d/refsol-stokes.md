# Added

## English

- `galerkin-refsol`: **`refsol.stokes`, closed-form steady Stokes flows.** Couette-Poiseuille channel, Hagen-Poiseuille pipe, Taylor-Couette flow between rotating cylinders (with the report-only Navier-Stokes pressure) and Kovasznay's flow with the body force that makes it an exact Stokes solution; pressure with zero mean over the stated domain. Checked by differences of the governing equations in 50-digit arithmetic and by flow rates, wall shear stresses and moments recomputed by quadrature. physmat gains `pressure`, `dynamic_viscosity`, `volumetric_flow_rate`, `volumetric_flow_rate_per_depth`, `wall_shear_stress`, `pressure_gradient`, `wall_velocity`, `angular_velocity`, `characteristic_velocity` and `moment_per_depth`; `velocity` now also names fluid velocity. [refsol.stokes](docs/packages/galerkin-refsol/stokes.md).

## 한국어

- `galerkin-refsol`: **정상 Stokes 유동 닫힌 꼴 `refsol.stokes`.** Couette–Poiseuille 채널, Hagen–Poiseuille 원관, 회전 원통 사이 Taylor–Couette 유동(보고용 Navier–Stokes 압력 포함), 정확한 Stokes 해가 되게 하는 체적력을 곁들인 Kovasznay 유동; 압력은 밝힌 영역에서 평균 0. 50자리 산술로 지배 방정식을 차분하고, 적분으로 다시 계산한 유량·벽 전단·모멘트로 확인합니다. physmat에 `pressure`, `dynamic_viscosity`, `volumetric_flow_rate`, `volumetric_flow_rate_per_depth`, `wall_shear_stress`, `pressure_gradient`, `wall_velocity`, `angular_velocity`, `characteristic_velocity`, `moment_per_depth`가 더해지고, `velocity`는 유체 속도도 가리킵니다. [refsol.stokes](packages/galerkin-refsol/stokes.md).
