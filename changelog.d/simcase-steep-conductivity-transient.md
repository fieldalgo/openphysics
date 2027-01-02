# Changed

## English

- `galerkin`, `simcase`: **steep k(T) tables in transient heat documents.** The transient heat solves (`thermal.transient2d` region documents and `thermal.transient3d`) now take the [second try by way of milder tables](docs/packages/galerkin/thermal_nonlinear_conductivity.md#solve) in each step or interval whose first try fails, and warn with `W-CONDUCTIVITY-RESOLUTION` on the last stored time ([details](docs/packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply)). A run that solved before is the same bit for bit.
  - A Newton step that leaves a table no longer says *extend the table* when the exact solution cannot reach the table's end: with no heat source, inward flux or coupled source, the temperature stays between the prescribed, ambient and initial temperatures, and when those lie inside every table the refusal (steady and transient) says at `physics.<name>` that the conductivity changes too steeply for these elements. A prescribed temperature outside a table, or a document with a source or flux, keeps *extend the table*.
  - A 2D transient prescribed temperature outside a table is now refused with the table's words instead of an unexplained error.
  - Validation on 288 registered runs against a 1D reference: 135 of 135 earlier solves unchanged; 32 of 153 earlier refusals now solve, none lost; *extend the table* where the exact solution stays inside, 53 before and 7 now (3D runs with a heat flux); 1 of 60 right runs warned. Recorded as registered, not met: 12 of 58 wrong runs (over 5 %) have no warning, since the warning reads only the last stored time, and the 7 flux runs that still say *extend the table*.

## 한국어

- `galerkin`, `simcase`: **과도 열 문서의 급한 k(T) 표.** 과도 열 풀이(`thermal.transient2d` 영역 문서와 `thermal.transient3d`)가 첫 시도가 실패한 걸음이나 구간마다 [더 완만한 표를 거치는 두 번째 시도](packages/galerkin/thermal_nonlinear_conductivity.md#풀이)를 쓰고, 마지막 저장 시각에서 `W-CONDUCTIVITY-RESOLUTION`으로 경고합니다([자세히](packages/simcase/thermal_conductivity_table.md#급히-바뀌는-표)). 전에 풀리던 실행은 비트까지 같습니다.
  - Newton 걸음이 표를 벗어나도 정확한 해가 표의 끝에 닿을 수 없으면 더는 *extend the table*이라고 하지 않습니다. 열원, 들어오는 열유속, 결합된 열원이 없으면 온도는 고정·주위·초기 온도 사이에 머물고, 그 온도들이 모든 표 안에 있으면 거부(정상과 과도)는 `physics.<이름>`에서 이 요소에는 열전도도가 너무 급히 바뀐다고 합니다. 표 밖의 고정 온도나 열원·열유속이 있는 문서는 *extend the table*을 그대로 씁니다.
  - 표 밖의 2D 과도 고정 온도는 설명 없는 오류 대신 표의 말로 거부합니다.
  - 1D 기준에 대한 등록된 실행 288개의 검증: 전에 풀리던 135개 중 135개가 그대로, 전에 거부되던 153개 중 32개가 이제 풀리고 잃은 것 없음, 정확한 해가 표 안인데 *extend the table*이라는 것이 전 53개에서 지금 7개(열유속이 있는 3D), 맞는 실행 60개 중 1개 경고. 등록했으나 미충족으로 기록: 틀린 실행(5 % 넘게) 58개 중 12개에 경고가 없음(경고는 마지막 저장 시각만 읽음), 그리고 여전히 *extend the table*이라는 열유속 실행 7개.
