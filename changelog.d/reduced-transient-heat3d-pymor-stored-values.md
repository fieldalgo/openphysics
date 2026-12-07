# Added

## English

- Tests: **stored pyMOR values for the reduced transient 3D heat bound.** A record in `tests/galerkin/reference_values/pymor/` holds pyMOR 2026.1.1's parabolic reduced-basis error bound (backward Euler), relative to the reduced space-time energy norm, at 64 test parameters and several basis sizes for two cases, evaluated with the same affine operators, capacity matrix, time stepping and basis. pyMOR stays a stored-only reference tool; it is not a dependency. It is a same-discretization, report-only comparison. [Stored reference values](docs/stored-reference-values.md).

## 한국어

- 시험: **축소 과도 3D 열 오차 한계의 pyMOR 저장값.** `tests/galerkin/reference_values/pymor/`의 레코드에 두 사례의 시험 매개변수 64개와 여러 기저 크기에서 pyMOR 2026.1.1의 포물형 축소 기저 오차 한계(후진 Euler, 축소 시공간 에너지 노름 대비)를 같은 아핀 연산자·용량 행렬·시간 진행·기저로 계산한 값을 담았습니다. pyMOR는 계속 저장값 전용 레퍼런스 도구이며 의존성이 아닙니다. 같은 이산화의 보고 전용 비교입니다. [저장된 기준값](stored-reference-values.md).
