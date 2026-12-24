# Added

## English

- `simcase`: **transient conjugate heat documents, `thermal.transient_conjugate2d`.** The `thermal.conjugate2d` document with a transient study and an initial temperature: the flow is solved once, steady, as the steady kind solves it, and the temperature of every region at the study times by `galerkin.transient_conjugate_heat`. Every material gives its volumetric heat capacity. No key order of the document decides anything: a point two velocity names share takes the smaller velocity, as in the steady kind, and the heat maps are read in name order. The summary gives the region temperatures at every study time and the heat stored, brought and carried away per interval. The engine's warnings have codes of their own: `W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION`, `W-LOAD-RESOLUTION` and `W-ADVECTED-REGIONS`. Registered before the code: the run equals a direct engine call bit for bit, and a long run ends at the steady kind to 4.0e-11 of the rise. Example `transient_conjugate_channel`. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md).

## 한국어

- `simcase`: **과도 공액 열전달 문서 `thermal.transient_conjugate2d`.** `thermal.conjugate2d` 문서에 과도 study와 초기 온도를 더한 것입니다. 유동은 정상 종류처럼 한 번 정상으로 풀고, 모든 영역의 온도는 study 시각마다 `galerkin.transient_conjugate_heat`로 풉니다. 모든 재료는 체적 열용량을 줍니다. 문서의 키 순서는 아무것도 정하지 않습니다. 공유하는 속도 점은 벽을 먼저, 그다음 나머지를 이름 순서로 받습니다. 요약은 study 시각마다 영역 온도와, 구간마다 저장되고 들어오고 실려 나간 열을 줍니다. 엔진 경고는 자기 코드(`W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION`, `W-LOAD-RESOLUTION`, `W-ADVECTED-REGIONS`)를 받습니다. 코드보다 먼저 등록한 기준: 실행은 엔진을 직접 부른 것과 비트 단위로 같고, 긴 실행은 정상 종류에 상승의 4.0e-11까지 닿습니다. 예제 `transient_conjugate_channel`. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md).
