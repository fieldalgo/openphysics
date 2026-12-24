# Added

## English

- `simcase`: **transient heat documents estimate the error of long time steps and warn (`W-TIME-STEP`).** One step of 50 s on a warming plate was 17 K of 100 K off without notice. `thermal.transient2d` and `thermal.transient3d` now estimate the error from neighbouring steps, without solving again, and name a shorter step. `simcase.time_step_error.time_error` gives the estimate per node and time for any backward-Euler or BDF2 history. The solutions do not change. The examples `transient_thermal_boundary` and `transient_thermal_regions` now take steps of 5 s (16 instead of 4, and 36 instead of 8). [Page](docs/packages/simcase/thermal_transient2d.md#time-error-of-long-steps).

## 한국어

- `simcase`: **과도 열 문서가 긴 시간 단계의 오차를 어림해 경고합니다(`W-TIME-STEP`).** 데워지는 판을 50 s 한 단계로 풀면 100 K 가운데 17 K가 틀려도 아무 말이 없었습니다. 이제 `thermal.transient2d`와 `thermal.transient3d`가 다시 풀지 않고 이웃한 단계에서 오차를 어림하며, 더 짧은 단계를 알립니다. `simcase.time_step_error.time_error`는 후진 오일러나 BDF2 이력이면 무엇이든 절점마다, 시각마다 어림을 줍니다. 해는 바뀌지 않습니다. 예제 `transient_thermal_boundary`와 `transient_thermal_regions`는 이제 5 s 단계로 풉니다(4 → 16단계, 8 → 36단계). [문서](packages/simcase/thermal_transient2d.md#긴-단계의-시간-오차).
