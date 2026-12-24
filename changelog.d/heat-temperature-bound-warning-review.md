# Fixed

## English

- `galerkin`: **the heat solves' bound check keeps its record when solves run in parallel threads**, and **the heat warning (kind "heat") no longer fires on a face that has reached its ambient**: such a face carries no heat to judge, and its E is recorded as None with the reason. The page now says what a transient judged at its last time can hide, what the held-out references are, and that an empty cause list means nothing about obtuse angles when `obtuse_checked` is False. [Strong convection on coarse meshes](docs/packages/galerkin/thermal_flux_robin.md).

## 한국어

- `galerkin`: **열 풀이의 범위 검사가 병렬 스레드에서 돌린 풀이에서도 기록을 남기고**, **열 경고(kind "heat")가 주변 온도에 이른 면에서는 더 나오지 않습니다.** 그런 면에는 판정할 열이 없으므로 E를 None과 이유로 기록합니다. 문서에 마지막 시각에서 판정하는 과도가 숨기는 것, 검증 사례의 기준값이 무엇인지, `obtuse_checked`가 False일 때 빈 원인 목록이 둔각에 대해 아무것도 말하지 않는다는 점을 적었습니다. [거친 망에서의 강한 대류](packages/galerkin/thermal_flux_robin.md).
