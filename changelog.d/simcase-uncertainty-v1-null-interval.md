# Changed

## English

- `simcase`: **A reader of `simcase-uncertainty-v1` files can now meet a null quantile interval.** Where a quantile's interval is withheld, beside the outermost samples (min(q, 1 − q) below 3/(2N)), its `interval` is `null` and `interval_withheld` gives the reason; its `value` and `replicates` are kept. The stored v1 record of the tests changes in exactly those keys for q 0.05 and 0.95 at N = 16. [Uncertainty and sensitivity analysis](docs/packages/simcase/uncertainty.md#what-it-reports)

## 한국어

- `simcase`: **`simcase-uncertainty-v1` 파일을 읽는 쪽이 이제 null인 분위수 구간을 만날 수 있습니다.** 가장 바깥 표본 곁(min(q, 1 − q)가 3/(2N) 미만)이라 분위수의 구간을 보류하면 `interval`은 `null`이고 `interval_withheld`가 이유를 줍니다. `value`와 `replicates`는 그대로 둡니다. 시험이 저장한 v1 기록은 N = 16의 q 0.05와 0.95에서 바로 그 키들만 바뀝니다. [불확도와 민감도 분석](packages/simcase/uncertainty.md#보고하는-것)
