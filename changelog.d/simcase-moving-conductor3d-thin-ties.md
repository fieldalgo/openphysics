# Changed

## English

- `simcase`: **`W-MOVING-THIN`'s count is rounded to two decimals before it is compared with 2.** A mesh made for two elements through a body counts 1.995 to 2.004 by the median on unstructured meshes, and before this one such mesh warned and another did not. The potential's estimate now also says that it is for the meshed shape: flat faces make a coarse round body smaller. [3D moving conductors](docs/packages/simcase/em_moving_conductor3d.md).

## 한국어

- `simcase`: **`W-MOVING-THIN`의 개수는 소수 둘째 자리로 반올림한 뒤 2와 비교합니다.** 몸을 지나는 요소 둘을 겨냥한 메시는 비정형 메시에서 중앙값으로 1.995~2.004가 나와, 전에는 그런 메시 하나는 경고하고 다른 하나는 경고하지 않았습니다. 퍼텐셜의 추정은 이제 메시한 모양에 대한 것이라고도 말합니다: 평평한 면은 거친 둥근 몸을 작게 만듭니다. [3D 이동 도체](packages/simcase/em_moving_conductor3d.md).
