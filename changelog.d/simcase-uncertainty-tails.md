# Fixed

## English

- `simcase`: **`simcase.uncertainty` withholds a quantile beyond its samples and never gives an exceedance interval of zero width.** A quantile q below 1/(2N) or above 1 − 1/(2N), N the smallest replicate's count, returned the largest or smallest sample with a narrow interval that was wrong (q 0.9999 of a standard normal at 256 × 8: 2.97 against 3.72, 0 of 40 intervals covering); it is now `null`, and `withheld` gives the samples per replicate it needs, ⌈1/(2 min(q, 1 − q))⌉ (q 0.999: 500). When every replicate counted the same nonzero number of samples above a threshold the interval had zero width (19 of 100 seeds at P = 0.0234, N = 64, R = 4, coverage 81 %); it is now p ± 1/N, clipped, with a note (coverage 100 of 100). Every other value is unchanged bit for bit. [Uncertainty](docs/packages/simcase/uncertainty.md#what-it-reports).

## 한국어

- `simcase`: **`simcase.uncertainty`가 표본 밖의 분위수를 보류하고, 폭이 0인 초과확률 구간을 주지 않습니다.** 1/(2N)보다 작거나 1 − 1/(2N)보다 큰 분위수 q(N은 가장 작은 반복의 표본 수)는 가장 크거나 작은 표본을 틀린 좁은 구간과 함께 돌려주었습니다(표준 정규의 256 × 8에서 q 0.9999: 3.72에 대해 2.97, 구간 40개 중 0개가 덮음). 이제 `null`이고, `withheld`가 반복마다 필요한 표본 수 ⌈1/(2 min(q, 1 − q))⌉를 줍니다(q 0.999: 500). 모든 반복이 문턱을 넘는 표본을 0이 아닌 같은 개수만큼 세면 구간의 폭이 0이었습니다(N = 64, R = 4, P = 0.0234에서 시드 100개 중 19개, 포함률 81 %). 이제 자른 p ± 1/N과 그 말을 줍니다(100개 중 100개 포함). 나머지 값은 모두 비트 단위로 그대로입니다. [불확도](packages/simcase/uncertainty.md#보고하는-것).
