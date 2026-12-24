# Fixed

## English

- `physmat`: **the density of `standard_air` and `ciddor_air` is refused outside −40 to +100 °C**, the range Ciddor (1996) states, as the refractive index already was. It used to answer at any temperature: −578.7 kg/m³ for `standard_air` at 1 K, and about half the density of dry air for air at 50 % humidity at 400 K. Values inside the range are unchanged. A material built with `strict=False` still extrapolates, but not to a density that is not positive. [Air](docs/packages/physmat/overview.md#air-ciddor-1996).

## 한국어

- `physmat`: **`standard_air`와 `ciddor_air`의 밀도를 Ciddor(1996)가 적은 범위인 −40~+100 °C 밖에서 거부합니다.** 굴절률은 전부터 그랬습니다. 지금까지는 어떤 온도에서나 답했습니다. `standard_air`는 1 K에서 −578.7 kg/m³, 습도 50 %의 공기는 400 K에서 건조 공기 밀도의 절반쯤이었습니다. 범위 안의 값은 바뀌지 않습니다. `strict=False`로 만든 재료는 전처럼 외삽하지만, 양수가 아닌 밀도는 내지 않습니다. [공기](packages/physmat/overview.md#공기-ciddor-1996).
