# Added

## English

- `simcase` Studio CAD: a run that warns `W-SEPARATED-COARSE` (a separated pair the mesh does not part on more than 10 % of its touching area) opens and is kept in the session like any other: the steady heat run and transient heat, electric, Joule, structural, thermo-structural and natural-frequency studies read the warning in their records' `values.warnings`, and Results says under the run which pair it is, on what share of its touching area the two bodies are not apart, and that a smaller mesh size at the touching faces parts them. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` Studio CAD: `W-SEPARATED-COARSE`(메시가 맞닿은 면적의 10 %를 넘게 떼어 놓지 못한 분리 쌍)를 알리는 실행도 다른 실행처럼 열리고 세션에 남습니다. 정상 열해석 실행과 과도 열, 전기, 줄, 구조, 열-구조, 고유 진동수 스터디가 기록의 `values.warnings`에서 그 경고를 읽고, 결과는 실행 아래에 어느 쌍인지, 맞닿은 면적 가운데 얼마에서 두 바디가 떨어져 있지 않은지, 맞닿은 면의 메시 크기를 줄이면 떨어진다는 것을 알려 줍니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
