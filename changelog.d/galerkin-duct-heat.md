# Added

## English

- `galerkin`: **Temperature in liquid-metal ducts.** `galerkin.duct_heat.solve_duct_heat` takes a `solve_mhd_duct` result and gives the fully developed temperature on the section: wall temperature above the bulk, Nusselt numbers and the rise along the duct, with the flow's own Joule and viscous heat, solid walls, a local heat flux or walls of one temperature. `heat_source_density()` of the liquid-metal results gives that heat to `solve_conjugate_heat`, which now also takes an `MhdFlowResult` as velocity and an array as source; its other results are unchanged to the last bit. Registered before the code and met: Nusselt numbers within 1.1e-5 of the closed form between plates (Ha 10 to 100) and within 3.2e-5 of a separate spectral solution of our own for square ducts. Not covered: the thermal entry length, buoyancy, turbulence. [Heat in liquid-metal flow](docs/packages/galerkin/duct_heat.md).

## 한국어

- `galerkin`: **액체금속 관로의 온도.** `galerkin.duct_heat.solve_duct_heat`는 `solve_mhd_duct`의 결과를 받아 단면의 완전 발달 온도를 줍니다. 혼합 평균보다 높은 벽 온도, Nusselt 수, 관로를 따른 온도 상승이며, 유동이 내는 줄 발열과 점성 발열, 고체 벽, 국소 열유속이나 온도가 하나인 벽을 다룹니다. 액체금속 결과의 `heat_source_density()`는 그 열을 `solve_conjugate_heat`에 줍니다. 이 함수는 이제 `MhdFlowResult`를 속도로, 배열을 열원으로도 받으며 다른 결과는 마지막 비트까지 그대로입니다. 코드를 쓰기 전에 등록한 기준을 충족합니다: Nusselt 수가 평판 사이의 닫힌 식과 1.1e-5(Ha 10~100), 정사각형 관로에서 따로 만든 자체 스펙트럼 풀이와 3.2e-5 안에서 맞습니다. 열 입구 길이, 부력, 난류는 다루지 않습니다. [액체금속 유동의 열](packages/galerkin/duct_heat.md).
