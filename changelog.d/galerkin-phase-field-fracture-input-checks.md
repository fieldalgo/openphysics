# Fixed

## English

- `galerkin`: `galerkin.phase_field_fracture2d` refuses by name a part of the body free to move rigidly and a
  node in no triangle (before: a Newton failure or "Factor is exactly singular"), a `damage_tolerance` above 1,
  and a `prescribed_damage` below the node's `initial_damage` (before: silently lowered); it warns when the length
  scale is more than 10 times the body's size (a unit slip); refusal messages show plain numbers, not
  `np.float64(...)`. [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md).

## 한국어

- `galerkin`: `galerkin.phase_field_fracture2d`는 강체 운동이 자유로운 몸체의 부분과 어느 삼각형에도 없는 절점(전에는
  Newton 실패나 "Factor is exactly singular"), 1보다 큰 `damage_tolerance`, 절점의 `initial_damage`보다 작은
  `prescribed_damage`(전에는 말없이 낮춤)를 이름으로 거부합니다. 길이 척도가 몸체 크기의 10배를 넘으면(단위 실수)
  경고하고, 거부 메시지는 `np.float64(...)`가 아닌 수를 보입니다. [상장 파괴](packages/galerkin/phase_field_fracture2d.md).
