# Added

## English

- `simcase` Studio: **the record of a study that lists its bodies** (version 16 section 18.5). Its field and surface hold the listed bodies only. `mesh.solved_tetrahedra` follows `tetrahedra` with the listed bodies' tetrahedra. `values.unused_conditions` comes last and lists the structural conditions that took no part, only when there are any. This holds on the synchronous route and the job route, at element order 1 and 2. The part of a listed face that touches a left-out body is not in the record's surface until the worker's contact pairs name it.

## 한국어

- `simcase` Studio: **바디를 나열한 연구의 기록**(버전 16 18.5절)입니다. 기록의 필드와 표면에는 나열한 바디만 듭니다. `mesh.solved_tetrahedra`가 `tetrahedra` 바로 뒤에 나열한 바디의 사면체 수를 줍니다. `values.unused_conditions`가 맨 뒤에서 연구에 들지 않은 구조 조건을 나열하며, 그런 조건이 있을 때만 씁니다. 동기 경로와 작업 경로, 요소 차수 1과 2에서 모두 그렇습니다. 나열한 면 가운데 빠진 바디에 닿는 부분은 작업기의 접촉 쌍이 이름을 줄 때까지 기록의 표면에 들지 않습니다.
