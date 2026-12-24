# Added

## English

- `simcase`: **With several curves, a parameter that one curve alone fixes says so at the parameter.** When exactly one curve determines a parameter by itself and no direction that this curve and the other curves both determine reaches it, the parameter's `flags` and its report line carry "only curve 'flux' determines k; nothing else in these data checks it". Before, only "against the other curves: not testable" said it, among the curve lines: in the slab of two load cases, the curve `flux` written with 1000 W/m² where its data were made with 1200 gave k = 1.665 [1.655, 1.676] W/(m K) against a truth of 2, probability 0.85, with no word at k. [Parameter fitting](docs/packages/simcase/fit.md#several-curves).

## 한국어

- `simcase`: **곡선이 여럿일 때 한 곡선만 정하는 매개변수는 그 매개변수에서 그렇다고 말합니다.** 정확히 한 곡선이 혼자 매개변수를 정하고, 그 곡선과 나머지 곡선들이 함께 정하는 방향 중 어느 것도 그 매개변수에 닿지 않으면, 매개변수의 `flags`와 보고의 그 줄에 "only curve 'flux' determines k; nothing else in these data checks it"가 붙습니다. 전에는 곡선 줄들 사이의 "against the other curves: not testable"만 그것을 말했습니다. 두 하중 사례의 평판에서 데이터는 1200 W/m²로 만들었는데 곡선 `flux`에 1000 W/m²를 쓰면 참값 2에 대해 k = 1.665 [1.655, 1.676] W/(m K), 확률 0.85였고 k에는 아무 말이 없었습니다. [매개변수 맞춤](packages/simcase/fit.md#여러-곡선).
