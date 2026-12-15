# Changed

## English

- tests: **on macOS and Windows, the axisymmetric Stokes A4 cross-check compares its mesh keys within the record's rounding grid, and the mesh-control grading check compares a node-count ratio.** A4 checks there that each (r, z) key is within 1e-12 of the stored one before its unchanged 1e-10 comparison; the grading check asserts that the graded-to-ungraded node ratio lies nearer, in log, to its Linux ratio than to the outcomes the test excludes. Linux keeps the hash and the exact counts. [Development, tests pinned by a Linux hash](docs/development.md#tests-pinned-by-a-linux-hash).

## 한국어

- tests: **macOS와 Windows에서 축대칭 Stokes A4 교차 검증은 메시 키를 기록의 반올림 격자 안에서 비교하고, 메시 제어 세분 검사는 절점 수의 비를 비교합니다.** A4는 그 플랫폼에서 (r, z) 키가 저장된 키와 1e-12 안인지 확인한 뒤 그대로인 1e-10 비교를 합니다. 세분 검사는 세분한 메시와 제어 없는 메시의 절점 수 비가 시험이 배제하는 결과보다 Linux 비에 log상 더 가까운지 단언합니다. Linux는 해시와 정확한 수를 유지합니다. [개발, Linux 해시로 고정한 시험](development.md#linux-해시로-고정한-시험).
