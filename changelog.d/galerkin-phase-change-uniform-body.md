# Fixed

## English

- `galerkin.phase_change`: **a body at one temperature with nothing applied is solved**, in `solve_phase_change_heat` and `solve_phase_change_heat_regions`. Conduction was computed from absolute temperatures, and the rounding of about 300 K left heat rates that did not balance, so 10 of 24 such bodies raised `PhaseChangeConvergenceError`. Conduction and convection now act on differences from one temperature. Other results change slightly: in the tests temperatures by at most 1.4e-13 relative, and at the front node of an isothermal melting problem the enthalpy by 5.1e-11, the liquid fraction by 1.0e-10 and the heat flux by 8.1e-11. [Phase change](docs/packages/galerkin/phase_change.md).
- `galerkin.phase_change`: **a body at its convection ambient temperature is solved** (a room at 20 °C before the heater starts), in both solves. Its net rates are rounding only, and the balance's rounding term, capped at 1e-6 of them, refused 42 of 48 such runs. A balance is now also kept within 4 eps of the convection term's own summands (h A |T| and the ambient load), not capped by the rates; a wrong heat of 1e-9 of a real load is still refused.

## 한국어

- `galerkin.phase_change`: `solve_phase_change_heat`와 `solve_phase_change_heat_regions` 모두 **온도가 고르고 아무것도 걸지 않은 물체를 풉니다.** 전도를 절대 온도로 계산해서, 300 K 정도의 반올림이 수지가 맞지 않는 열률로 남았습니다. 이런 물체 24가지 가운데 10가지가 `PhaseChangeConvergenceError`로 거절됐습니다. 이제 전도와 대류를 한 온도와의 차로 계산합니다. 다른 결과는 조금 바뀝니다. 시험에서 온도는 상대 1.4e-13 이하, 등온 융해 문제의 앞면 절점에서 엔탈피는 5.1e-11, 액상률은 1.0e-10, 열유속은 8.1e-11입니다. [상변화](packages/galerkin/phase_change.md).
- `galerkin.phase_change`: 두 풀이 모두 **대류 주위 온도에 있는 물체를 풉니다**(히터를 켜기 전 20 °C의 방). 순 열률이 반올림뿐이라, 그 1e-6로 상한을 둔 수지의 반올림 항으로는 이런 실행 48개 중 42개를 거부했습니다. 이제 불균형이 대류 항 자신의 가수(h A |T|와 주위 온도 하중)의 4 eps 안이면 열률 상한 없이 수지를 맞은 것으로 봅니다. 실제 하중의 1e-9만큼 틀린 열은 여전히 거부합니다.
