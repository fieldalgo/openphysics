# Changed

## English

- `galerkin`, `simcase`: **buoyant flow solves assemble their heat equation faster**, steady and transient. The transient warm-up of a glazing cavity takes 4.0 s of processor time instead of 5.8 s. Answers change by rounding only (4e-15 of the largest speed there). [Buoyant flow](docs/packages/galerkin/transient_buoyant_flow.md).

## 한국어

- `galerkin`, `simcase`: **부력 유동 풀이가 열 방정식을 더 빨리 조립합니다**(정상, 과도). 창유리 공기층이 데워지는 과도 예제의 프로세서 시간이 5.8초에서 4.0초로 줄었습니다. 답은 반올림만큼만 달라집니다(그 예제의 최대 속력에서 4e-15). [부력 유동](packages/galerkin/transient_buoyant_flow.md).
