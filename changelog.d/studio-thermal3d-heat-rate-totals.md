# Changed

## English

- `simcase` Studio: **the 3D steady heat values give the convection, radiation and natural convection totals.** The values of a `thermal.steady3d` run (`/api/model3d/runs/<run>/values`) add `outward_convective_heat_rate`, `outward_radiative_heat_rate` and `outward_natural_convective_heat_rate` (W, the simcase summary's totals), each only when the document gives `convection`, `radiation` or `natural_convection`: one total per key, as the 2D results give them, with no rate per face name. Values of documents without these keys, and of the other 3D kinds, are unchanged. [Studio 3D](docs/packages/simcase/studio_3d.md).

## 한국어

- `simcase` Studio: **3D 정상 열 값이 대류·복사·자연대류 합계를 줍니다.** `thermal.steady3d` 실행의 값(`/api/model3d/runs/<run>/values`)은 문서에 `convection`, `radiation`, `natural_convection`이 있을 때만 각각 `outward_convective_heat_rate`, `outward_radiative_heat_rate`, `outward_natural_convective_heat_rate`(W, simcase 요약의 합계)를 더합니다. 2D 결과처럼 키마다 합계 하나이고, 면 이름별 열률은 없습니다. 이 키가 없는 문서와 다른 3D kind의 값은 그대로입니다. [Studio 3D](packages/simcase/studio_3d.md).
