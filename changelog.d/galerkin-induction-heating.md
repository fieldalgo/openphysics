# Added

## English

- `galerkin`: **Axisymmetric induction heating, one way and steady.** `AxisymmetricEddyCurrentResult` gains `joule_power_density` (W/m³), the element volume mean of the induced loss `1/2 sigma |omega A|^2`, whose volume integral equals `joule_power` to rounding; every earlier output is byte-identical. `galerkin.induction_heating.solve_steady_induction_heat` hands it to steady axisymmetric heat on the same mesh as an element heat source and checks the heat balance. Validated on a cylinder in a uniform axial field against the Bessel loss density and a closed-form radial temperature (Lommel integral): element-mean loss density ≤ 1.7e-4 at order 2, temperature ≤ 1.4e-4 at order 2, and against an independent scikit-fem assembly (≤ 6.4e-12). The temperature inside a nearly isothermal cylinder, relative to its 0.033 K span, misses its registered bound (4.5e-2 and 8.7e-2 > 2e-3; order met). [Induction heating](docs/packages/galerkin/induction_heating.md).

## 한국어

- `galerkin`: **축대칭 유도 가열(단방향, 정상).** `AxisymmetricEddyCurrentResult`에 `joule_power_density`(W/m³)가 생겼습니다. 유도 손실 `1/2 sigma |omega A|^2`의 요소 체적 평균이며, 체적 적분이 반올림 수준에서 `joule_power`와 같습니다. 기존 출력은 모두 바이트 단위로 같습니다. `galerkin.induction_heating.solve_steady_induction_heat`가 이를 같은 메시의 정상 축대칭 열에 요소 열원으로 넘기고 열 수지를 확인합니다. 균일한 축 방향 장 안의 원통에서 Bessel 손실 밀도와 닫힌 꼴 반지름 방향 온도(Lommel 적분)로 검증했고(요소 평균 손실 밀도 ≤ 1.7e-4, 차수 2; 온도 ≤ 1.4e-4, 차수 2), scikit-fem 독립 조립과도 비교했습니다(≤ 6.4e-12). 거의 등온인 원통 안 온도를 0.033 K 폭에 대한 상대값으로 본 기준은 등록 한계를 넘었습니다(4.5e-2, 8.7e-2 > 2e-3; 차수는 충족). [유도 가열](packages/galerkin/induction_heating.md).
