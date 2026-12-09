# Changed

## English

- `galerkin`: `MagnetostaticsResult` and `AxisymmetricMagnetostaticsResult` have a `magnetic_force(*, body, thickness, moment_origin=None)` method, and `galerkin.magnetostatics.magnetic_force(result, ...)` calls it. The force, the refusals and their messages are unchanged; a `copy.copy` of a result still gives the same force, and `copy.deepcopy` and `pickle` of a result still raise `TypeError`, as before. [Magnetostatics](docs/packages/galerkin/magnetostatics.md).

## 한국어

- `galerkin`: `MagnetostaticsResult`와 `AxisymmetricMagnetostaticsResult`에 `magnetic_force(*, body, thickness, moment_origin=None)` 메서드가 생겼고, `galerkin.magnetostatics.magnetic_force(result, ...)`가 이것을 부릅니다. 힘, 거부와 그 메시지는 바뀌지 않았습니다. 결과를 `copy.copy`한 것은 여전히 같은 힘을 주고, `copy.deepcopy`와 `pickle`은 전과 같이 `TypeError`를 냅니다. [정자기](packages/galerkin/magnetostatics.md).
