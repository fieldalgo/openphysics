# Fixed

## English

- `simcase`: **`thermal.conjugate2d` and `thermal.conjugate3d` no longer warn `W-ENERGY-BALANCE` for water at one temperature.** With no heat source every term of the energy balance is rounding (8e-12 W/m of about 1.9e4 carried through the 2D example), and the relative balance came out 1.0. Its scale now has a floor of 1e-9 of the enthalpy the flow carries through its boundaries, given in the summary as `rounding_floor`; a true imbalance above it still warns. [Conjugate heat transfer](docs/packages/simcase/conjugate_heat.md#results).

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`가 한 온도인 물에 `W-ENERGY-BALANCE`를 더는 내지 않습니다.** 열원이 없으면 에너지 수지의 모든 항이 반올림이고(2D 예제에서 나르는 약 1.9e4 W/m 가운데 8e-12), 상대 수지가 1.0으로 나왔습니다. 이제 그 크기에 흐름이 경계로 나르는 엔탈피의 1e-9라는 바닥이 있고, 요약에 `rounding_floor`로 나옵니다. 그보다 큰 진짜 불균형은 여전히 경고합니다. [공액 열전달](packages/simcase/conjugate_heat.md#결과).
