# Added

## English

- `galerkin`: **2D viscoelastic flow says when the mesh may not resolve the polymer stress.** `ViscoelasticFlowResult` has a new field `resolution_indicator`: at each vertex, the largest jump of the log-conformation gradient between neighbouring triangles, times the cell size, weighted by the polymer stress. When its largest value reaches 0.27, `solve_viscoelastic_flow` issues a `ViscoelasticResolutionWarning` naming the value, the place, the share of vertices above the threshold and a cell size to try. The threshold was fixed on 30 calibration runs. Their two classes overlap: 2 of the 14 runs with a stress error of 2 % or less warn, and no run with 10 % or more is silent. The held-out runs could not decide the registered gate ("not decidable"), and four registered V2/V3 channel runs with an error of about 1–2 % warn ("registered, not met"); the page lists both. Results are unchanged. [2D viscoelastic flow](docs/packages/galerkin/viscoelastic_flow2d.md#resolution-warning).

## 한국어

- `galerkin`: **2D 점탄성 유동이 메시가 고분자 응력을 풀지 못할 수 있을 때 알립니다.** `ViscoelasticFlowResult`에 새 필드 `resolution_indicator`가 생겼습니다. 꼭짓점마다 이웃 삼각형 사이 로그 형상 텐서 기울기의 가장 큰 도약에 셀 크기를 곱하고 고분자 응력으로 무게를 준 값입니다. 그 최댓값이 0.27에 이르면 `solve_viscoelastic_flow`가 값, 위치, 문턱 이상인 꼭짓점의 몫, 시도할 셀 크기를 적은 `ViscoelasticResolutionWarning`을 냅니다. 문턱은 보정 실행 30개로 정했습니다. 두 부류는 겹칩니다. 응력 오차 2 % 이하인 14개 중 2개가 경고하고, 10 % 이상인 실행은 모두 경고합니다. 보류한 실행으로는 등록한 기준을 판정할 수 없었고("판정 불가"), 오차가 약 1–2 %인 등록 V2/V3 채널 실행 넷이 경고합니다("등록, 미충족"). 페이지에 둘 다 적었습니다. 결과는 바뀌지 않습니다. [2D 점탄성 유동](packages/galerkin/viscoelastic_flow2d.md#해상도-경고).
