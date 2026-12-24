# Fixed

## English

- `galerkin`, `simcase`: **the inflow of a transient species run counts what a held boundary takes up at the first time.** Where the given initial concentration differs from the prescribed one, the boundary nodes take their value at once; that amount was missing from both `diffusive_inflow` and `accumulation`, so the reported inflow was up to 71 % too small on coarse meshes while the balance closed to rounding. It is now counted, and named `first_instant_inflow`. `accumulation` of a run is the content of the last state minus that of the given initial one, so `closure` compares two separate counts. No concentration and no step changes. [Page](docs/packages/galerkin/species_transport.md).

## 한국어

- `galerkin`, `simcase`: **화학종 시간 계산의 유입에 농도를 붙든 경계가 첫 시각에 받아들인 양을 넣습니다.** 준 초기 농도가 지정 농도와 다르면 경계 절점이 곧바로 지정값을 갖는데, 그 양이 `diffusive_inflow`와 `accumulation` 양쪽에서 빠져 있었습니다. 그래서 거친 메시에서 보고된 유입이 71 %까지 적은데도 수지는 반올림 수준으로 닫혔습니다. 이제 이 양을 세고 `first_instant_inflow`로 이름 붙여 적습니다. 계산 전체의 `accumulation`은 마지막 상태의 양에서 준 초기 상태의 양을 뺀 값이므로, `closure`는 따로 센 두 값을 견줍니다. 농도와 스텝은 바뀌지 않습니다. [문서](packages/galerkin/species_transport.md).
