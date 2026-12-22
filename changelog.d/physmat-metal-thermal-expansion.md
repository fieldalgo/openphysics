# Added

## English

- `physmat`: **thermal expansion versus temperature of copper and tungsten.** `copper_vs_temperature` gains the expansion coefficient at 293–560 K (NIST SRM 736) and `tungsten_vs_temperature` at 180–750 K (NBS SRM 737). The second sources are Bureau of Standards length equations of 1922 and 1925; the largest spreads are 1.76 % at 560 K and 4.96 % at 180 K (tolerance 5 %). A printed length polynomial in degrees Celsius converts by a new exact rule, `alpha_from_length_polynomial`. The wider ranges of the certificates have no second source and are not entered. [Further metals](docs/packages/physmat/overview.md#further-metals).

## 한국어

- `physmat`: **구리와 텅스텐의 온도별 열팽창을 더합니다.** `copper_vs_temperature`에 293–560 K 팽창 계수(NIST SRM 736), `tungsten_vs_temperature`에 180–750 K 팽창 계수(NBS SRM 737)가 붙습니다. 두 번째 출처는 표준국의 1922년과 1925년 길이 식이며, 최대 차이는 560 K에서 1.76 %, 180 K에서 4.96 %입니다(허용 5 %). 섭씨로 인쇄된 길이 다항식은 새 정확한 규칙 `alpha_from_length_polynomial`로 바꿉니다. 인증서의 더 넓은 범위는 두 번째 출처가 없어 넣지 않습니다. [그 밖의 금속](packages/physmat/overview.md#그-밖의-금속).
