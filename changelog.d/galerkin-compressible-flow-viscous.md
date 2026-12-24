# Added

## English

- `galerkin`: **viscous 2D compressible flow (laminar Navier–Stokes)** in `galerkin.compressible_flow`, with `transport_model=` on `solve_compressible_flow_2d`.
  - **Physics.** The Stokes stress and Fourier heat conduction, from `ConstantTransport` or `SutherlandTransport`, whose coefficients you give; there are no default values. `NoSlipWall` walls can be at rest or moving along themselves, adiabatic or isothermal. The result adds the wall traction, shear stress and heat flux at the wall edges.
  - **Scheme.** Edge gradients average the two cells' unlimited least-squares gradients and correct the edge-normal part. The viscous limit enters the time step. Without a transport model the results are bit-identical to before.
  - **Validation.** Gates were registered before the code, with three amendments. Met:
    - wall fluxes of quadratic profiles at aspect ratios 1–100;
    - the decaying shear wave (second order, rate within 4e-4);
    - Couette flow with viscous heating (second order; heat flux within 2e-4);
    - the adiabatic Couette wall temperature;
    - viscous conservation to 1e-14;
    - refusals and injected defects.
  - **Registered, not met.** Flat plates against the compressible similarity solution: c_f 3.1 % at M 0.2 and 7.9–11.5 % at M 2 and 5. The plate ran to the outlet; with the plate continued past the measured region, 0.3–2.5 % (post hoc). At M 5 an adiabatic plate is outside the zero-pressure-gradient solution (viscous interaction). Cylinders against the incompressible engine: drag −10.8 % at Re 40 (M → 0) and −14.6 % at Re 20. The inlet that fixes the totals gives a 5–12 % slower stream; with the same inflow the difference is +1.5 % on the finer mesh (study).
  - No external flow solver was compared.

  `physmat` adds `sutherland_temperature` and `prandtl_number`. [2D compressible flow](docs/packages/galerkin/compressible_flow.md#viscous-validation-stage-2).

## 한국어

- `galerkin`: **점성 2D 압축성 유동(층류 Navier–Stokes)**: `galerkin.compressible_flow`의 `solve_compressible_flow_2d`에 `transport_model=`을 더합니다.
  - **물리.** Stokes 응력과 Fourier 열전도를 `ConstantTransport` 또는 `SutherlandTransport`로 줍니다. 계수는 사용자가 주며 기본값은 없습니다. `NoSlipWall` 벽은 정지하거나 제 면을 따라 움직일 수 있고, 단열이나 등온입니다. 결과에 벽 모서리의 벽 견인력, 전단 응력, 열유속이 더해집니다.
  - **기법.** 모서리 기울기는 두 셀의 제한하지 않은 최소제곱 기울기의 평균에 법선 보정을 더한 것입니다. 시간 간격에 점성 한계가 들어갑니다. 수송 모델이 없으면 결과는 전과 비트까지 같습니다.
  - **검증.** 판정 기준은 코드보다 먼저 등록했고 개정이 셋입니다. 충족한 것:
    - 종횡비 1–100에서 이차 분포의 벽 플럭스;
    - 감쇠하는 전단파(2차, 감쇠율 4e-4 안);
    - 점성 가열 Couette 유동(2차, 열유속 2e-4 안);
    - 단열 Couette 벽 온도;
    - 1e-14까지의 점성 보존;
    - 거부와 주입 결함.
  - **등록, 미충족.** 압축성 상사해와 비교한 평판: c_f가 M 0.2에서 3.1 %, M 2와 5에서 7.9–11.5 %입니다. 평판이 출구까지 이어져 있었고, 측정 구간 뒤로 평판을 늘리면 0.3–2.5 %입니다(사후). M 5 단열 평판은 영압력구배 해의 범위 밖입니다(점성 상호작용). 비압축 엔진과 비교한 원기둥: 항력이 Re 40에서 −10.8 %(M → 0), Re 20에서 −14.6 %입니다. 전압·전온을 고정하는 입구는 유속을 5–12 % 낮춥니다. 같은 유입을 주면 고운 메시에서 +1.5 %입니다(연구).
  - 외부 유동 해석기와는 비교하지 않았습니다.

  `physmat`에 `sutherland_temperature`와 `prandtl_number`를 더합니다. [2D 압축성 유동](packages/galerkin/compressible_flow.md#점성-검증2단계).
