# Fixed

## English

- `galerkin.phase_change`: **a body at one temperature with nothing applied is solved**, in `solve_phase_change_heat` and `solve_phase_change_heat_regions`. Conduction was computed from absolute temperatures, and the rounding of about 300 K left heat rates that did not balance, so 10 of 24 such bodies raised `PhaseChangeConvergenceError`. Conduction and convection now act on differences from one temperature. Other results change slightly: in the tests temperatures by at most 1.4e-13 relative, and at the front node of an isothermal melting problem the enthalpy by 5.1e-11, the liquid fraction by 1.0e-10 and the heat flux by 8.1e-11. [Phase change](docs/packages/galerkin/phase_change.md).

## 한국어

- `galerkin.phase_change`: `solve_phase_change_heat`와 `solve_phase_change_heat_regions` 모두 **온도가 고르고 아무것도 걸지 않은 물체를 풉니다.** 전도를 절대 온도로 계산해서, 300 K 정도의 반올림이 수지가 맞지 않는 열률로 남았습니다. 이런 물체 24가지 가운데 10가지가 `PhaseChangeConvergenceError`로 거절됐습니다. 이제 전도와 대류를 한 온도와의 차로 계산합니다. 다른 결과는 조금 바뀝니다. 시험에서 온도는 상대 1.4e-13 이하, 등온 융해 문제의 앞면 절점에서 엔탈피는 5.1e-11, 액상률은 1.0e-10, 열유속은 8.1e-11입니다. [상변화](packages/galerkin/phase_change.md).
