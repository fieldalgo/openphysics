# Fixed

## English

- simcase: **the `flow` block of `species.transport2d` refuses two names on the same edges.** Two names of `prescribed_velocity` and `traction` that share mesh edges (a side and a selection on it) are refused at the second one's path. Before, the first name written won on the shared points, or a traction was dropped silently. The net volume flow integrates the velocity over each exterior edge once, so a selection on a side no longer gives a net share of 1. [Page](docs/packages/simcase/species_transport2d.md#the-flow-block).

## 한국어

- simcase: **`species.transport2d`의 `flow` 블록이 같은 변에 놓인 두 이름을 거부합니다.** 격자 변을 공유하는 `prescribed_velocity`와 `traction`의 두 이름(변과 그 위의 선택)은 두 번째 이름의 경로에서 거부합니다. 전에는 공유한 점에서 먼저 쓴 이름이 말없이 이기거나 traction이 말없이 버려졌습니다. 순 체적 유량은 바깥 변마다 한 번씩 속도를 적분하므로, 변 위의 선택이 순 비율 1을 만들지 않습니다. [문서](packages/simcase/species_transport2d.md#흐름-블록).
