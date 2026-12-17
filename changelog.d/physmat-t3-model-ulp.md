# Fixed

## English

- Tests: **the physmat snapshot test T3 compares model evaluations at a temperature to within 4 ulp instead of exactly.** The same snapshot value, `Al` `thermal_conductivity` at 600 K, came out 1 ulp apart on different CI runner CPUs (229.51938577889894 against 229.5193857788989 on an AMD EPYC 7763), so a required check passed or failed with the runner. Constant values, units, sources and the key sets are still compared exactly, and the snapshot is not regenerated. The change was approved by the user.

## 한국어

- 시험: **physmat 스냅샷 시험 T3가 온도에서 모델을 평가한 값을 정확히 같은지 대신 4 ulp 이내로 비교합니다.** 같은 스냅샷 값(`Al` `thermal_conductivity` 600 K)이 CI 러너 CPU에 따라 1 ulp 달랐고(AMD EPYC 7763에서 229.51938577889894 대 229.5193857788989), 그래서 필수 검사가 러너에 따라 통과하거나 실패했습니다. 상수 값, 단위, 출처, 키 집합은 그대로 정확히 비교하고, 스냅샷은 다시 만들지 않습니다. 사용자가 승인한 변경입니다.
