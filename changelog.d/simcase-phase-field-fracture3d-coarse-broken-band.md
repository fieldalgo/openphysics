# Changed

## English

- `simcase`: the default tests of `mechanics.phase_field_fracture3d` also check, on the 0.1 mm mesh they already solve, that every tetrahedron the held crack crosses is broken at every step (before, only the slow tests of the shipped example did); no new solve. The S6 cost row records the 0.1 mm mesh over the default run's two steps: 3.60 times the estimate, above the factor 3, a recorded measurement, not the registered case. [Phase-field brittle fracture of a 3D component](docs/packages/simcase/mechanics_phase_field_fracture3d.md#validation).

## 한국어

- `simcase`: `mechanics.phase_field_fracture3d`의 기본 시험이, 이미 푸는 0.1 mm 메시에서 묶인 균열이 지나는 모든 사면체가 모든 단계에서 부서졌는지도 확인합니다(전에는 배포 예제의 slow 시험만 확인함). 새 풀이는 없습니다. S6 비용 행은 기본 실행 두 단계의 0.1 mm 메시를 기록합니다: 추정의 3.60배로 3배를 넘으며, 기록한 측정이고 등록한 사례가 아닙니다. [3D 구성 요소의 상장 취성 파괴](packages/simcase/mechanics_phase_field_fracture3d.md#검증).
