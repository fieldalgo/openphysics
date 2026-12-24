# Changed

## English

- Tests: the default selection of the 3D phase-field fracture tests (engine and `mechanics.phase_field_fracture3d`)
  takes 48 to 53 s on one thread instead of 129 s. The shipped example's tests, T1 before the onset on the 1 × 1 plate
  and the longer cases are slow-marked and listed in the topic's own shard pieces, so full runs of `main` still run
  them; the default run keeps S1's equality with the engine and S6 on the 0.1 mm mesh, review A's hold on the shipped
  mesh without the solve, and T1 on the plate scaled to 0.5 × 0.5, each with the same criterion.
  [Phase-field fracture 3D](docs/packages/galerkin/phase_field_fracture3d.md#validation).

## 한국어

- 시험: 3D 상장 파괴 시험(엔진과 `mechanics.phase_field_fracture3d`)의 기본 선택이 스레드 하나에서 129 s 대신 48~53 s 걸립니다.
  배포 예제의 시험, 1 × 1 판의 개시 전 T1, 더 긴 경우는 slow로 표시하고 주제 자체의 shard 조각에 올려 `main`의 전체 실행에서는
  여전히 돕니다. 기본 실행에는 0.1 mm 메시에서 엔진과 같은지 보는 S1과 S6, 풀이 없이 배포 메시에서 보는 검토 A의 묶음,
  0.5 × 0.5로 줄인 판의 T1이 남으며, 기준은 모두 같습니다.
  [3D 상장 파괴](packages/galerkin/phase_field_fracture3d.md#검증).
