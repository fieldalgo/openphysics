# Changed

## English

- `galerkin`, `simcase`: **3D electrostatics with a real permittivity is factored with a symmetric ordering.** An `em.electrostatics3d` document of 69,729 unknowns with its capacitance matrix takes 22 s instead of 172 s on one thread, and 1,182 MiB at the peak instead of 2,348 MiB. Results change at rounding level; a lossy (complex) permittivity keeps its factor and its bits ([details](docs/packages/galerkin/electrostatics_3d.md)).

## 한국어

- `galerkin`, `simcase`: **실수 유전율의 3D 정전기를 대칭 순서매김으로 분해합니다.** 정전용량 행렬을 함께 구하는 미지수 69,729개의 `em.electrostatics3d` 문서가 한 스레드에서 172초 대신 22초, 최대 메모리 2,348 MiB 대신 1,182 MiB로 풀립니다. 결과는 반올림 수준에서 바뀌고, 손실(복소) 유전율은 분해와 비트가 그대로입니다([자세히](packages/galerkin/electrostatics_3d.md)).
