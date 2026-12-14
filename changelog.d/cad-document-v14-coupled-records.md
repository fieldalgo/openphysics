# Added

## English

- `simcase`: **Studio reads the coupled run records of CAD document version 14.** A `joule` run whose conducting bodies take σ from a temperature table is read as `cad-joule-v3`, with `values.coupling`: the iteration count and the temperature and σ changes, per iteration for a steady run and per interval for a transient one, the last within the study's tolerances. A `thermo_structural` run with a table, over a coupled Joule heat study, or with `coupling.thermoelastic` is read as `cad-structural-v3`, with the thermal strain extremes and, for thermo-elasticity, each interval's thermoelastic heat in the heat balance, the displacement change in the coupling history, and the temperature, displacement and stress fields, on the mesh and on the surface, per saved time. A run without a table keeps its version 13 record, and the readers refuse a record whose name does not fit its document. Summaries add `coupling/iterations` and the thermal strain extremes; a coupled record and an uncoupled one are of different kinds.

## 한국어

- `simcase`: **Studio가 CAD 문서 버전 14의 연성 실행 기록을 읽습니다.** 전도 물체가 온도 표에서 σ를 얻는 `joule` 실행은 `cad-joule-v3`으로 읽으며, `values.coupling`에는 반복 수와 온도·σ 변화가 정상 실행에서는 반복마다, 과도 실행에서는 구간마다 들어 있고 마지막 값은 스터디의 허용오차 안에 있습니다. 표가 있거나, 연성 Joule 열 스터디 위에 있거나, `coupling.thermoelastic`을 가진 `thermo_structural` 실행은 `cad-structural-v3`으로 읽습니다. 이 기록에는 열변형률의 극값이 있고, 열탄성 연성이면 구간마다의 열탄성 열이 열 균형에, 변위 변화가 연성 이력에 들어 있으며 메시와 표면의 온도·변위·응력 장이 저장 시각마다 하나씩 있습니다. 표가 없는 실행은 버전 13 기록을 그대로 쓰며, 리더는 문서에 맞지 않는 이름의 기록을 거부합니다. 요약에는 `coupling/iterations`와 열변형률 극값이 더해지고, 연성 기록과 연성이 아닌 기록은 서로 다른 종류입니다.
