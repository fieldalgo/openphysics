# Added

## English

- `simcase`: **transient heat documents estimate the error of long time steps and warn (`W-TIME-STEP`).** One step of 50 s on a warming plate was 17 K of 100 K off without notice. `thermal.transient2d` and `thermal.transient3d` now estimate the error from neighbouring steps, without solving again, and name a shorter step. `simcase.time_step_error.time_error` gives the estimate per node and time for any backward-Euler or BDF2 history. The solutions do not change. The examples `transient_thermal_boundary` and `transient_thermal_regions` now take steps of 5 s (16 instead of 4, and 36 instead of 8). **The answer of the example `fatigue_power_cycle` changes:** with 80 steps instead of 11 its shortest life is 2.36e8 cycles, not 3.04e8, which was 35 % too long ([times and life](docs/packages/simcase/fatigue_life.md#validation)). [Page](docs/packages/simcase/thermal_transient2d.md#time-error-of-long-steps).

## 한국어

- `simcase`: **과도 열 문서가 긴 시간 단계의 오차를 어림해 경고합니다(`W-TIME-STEP`).** 데워지는 판을 50 s 한 단계로 풀면 100 K 가운데 17 K가 틀려도 아무 말이 없었습니다. 이제 `thermal.transient2d`와 `thermal.transient3d`가 다시 풀지 않고 이웃한 단계에서 오차를 어림하며, 더 짧은 단계를 알립니다. `simcase.time_step_error.time_error`는 후진 오일러나 BDF2 이력이면 무엇이든 절점마다, 시각마다 어림을 줍니다. 해는 바뀌지 않습니다. 예제 `transient_thermal_boundary`와 `transient_thermal_regions`는 이제 5 s 단계로 풉니다(4 → 16단계, 8 → 36단계). **예제 `fatigue_power_cycle`의 답이 바뀝니다:** 11단계 대신 80단계로 풀면 가장 짧은 수명이 3.04e8번이 아니라 2.36e8번입니다. 앞의 값은 35 % 길었습니다([시각과 수명](packages/simcase/fatigue_life.md#검증)). [문서](packages/simcase/thermal_transient2d.md#긴-단계의-시간-오차).
