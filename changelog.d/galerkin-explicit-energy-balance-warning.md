# Added

## English

- `galerkin`: **explicit dynamics warns when its energy balance is off.** A run of `solve_explicit_dynamics_3d` whose largest `|energy_balance_error|` over its steps is above `ENERGY_BALANCE_LEVEL = 1e-3` of its energy scale (the largest K + W + E_c + |W_ext| + |W_s| over the steps) ends with an `EnergyBalanceWarning`, judged at every step so that an error that cancels by the end is still named. Runs whose energy is below that of a strain of 1e-7 are not judged (rounding). The document kind's `W-EXPLICIT-ENERGY-BALANCE` takes the same level and does not repeat the warning. Without it, contact between deformable bodies that loses 2.9 % of its kinetic energy at a rim (D15) was silent. The page lists the tests and examples that now warn, with their ratios. [Explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md#result).

## 한국어

- `galerkin`: **양해법 동역학이 에너지 수지가 어긋나면 경고합니다.** 단계에 대한 `|energy_balance_error|`의 최대가 에너지 척도(단계에 대한 K + W + E_c + |W_ext| + |W_s|의 최대)의 `ENERGY_BALANCE_LEVEL = 1e-3`을 넘는 `solve_explicit_dynamics_3d` 실행은 `EnergyBalanceWarning`으로 끝나며, 단계마다 판정하므로 끝에서 상쇄되는 오차도 밝힙니다. 에너지가 변형 1e-7의 에너지보다 작은 실행은 판정하지 않습니다(반올림). 문서 종류의 `W-EXPLICIT-ENERGY-BALANCE`는 같은 수준을 쓰며 경고를 되풀이하지 않습니다. 이것이 없을 때는 가장자리에서 운동 에너지의 2.9 %를 잃는 변형체 접촉(D15)이 조용했습니다. 쪽에 이제 경고하는 시험과 예제를 비율과 함께 적었습니다. [양해법 동역학](packages/galerkin/explicit_dynamics3d.md#결과).
