# Added

## English

- `simcase`: a multiphysics sweep and `sweep_point` take one component of a vector, such as the inlet speed of a cooled part: `physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]` in a list, numbered from 0, and `physics.structure.prescribed_displacement.left.x` in an object. Each point is the document with that component written by hand, its arrays bit for bit. A whole vector, a number it does not have and the forms that cannot be swept are refused with the path or the form to write. Paths that were taken before mean what they meant; `optimize`, `uncertainty` and `fit` take no component yet and say so. See [sweeps](docs/packages/simcase/multiphysics_document.md#sweeps-one-value-several-points) and [one point of a sweep](docs/packages/simcase/sweep_point.md).

## 한국어

- `simcase`: 다중물리 sweep과 `sweep_point`가 벡터의 한 성분을 받습니다. 식힌 부품의 입구 속도가 그 예입니다. 목록이면 0부터 세는 번호로 `physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]`, 객체면 이름으로 `physics.structure.prescribed_displacement.left.x`라고 씁니다. 각 지점은 그 성분을 손으로 적은 문서이고 배열이 비트까지 같습니다. 벡터 전체, 없는 번호, 훑을 수 없는 형태는 쓸 경로나 형태를 알려 주며 거부합니다. 전에 받던 경로의 뜻은 그대로입니다. `optimize`, `uncertainty`, `fit`은 아직 성분을 받지 않고 그렇게 말합니다. [sweep](packages/simcase/multiphysics_document.md#sweep-값-하나-여러-지점)과 [스윕의 한 점](packages/simcase/sweep_point.md)을 보십시오.
