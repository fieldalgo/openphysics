# Added

## English

- `simcase`: **`em.moving_conductor3d` estimates, after the solve, how much of a moving body's loss its potential gets wrong, and warns above 5 %.** For a document driven by `applied_flux_density` alone, a quadratic potential fitted on the body to the discrete current removes a part G of its loss P that is error, and `W-MOVING-THIN` now also fires, from two elements through on, where G / (P − G) is above 5 %. The summary's motion entry gives it as `potential_error`. On held-out spinning discs, a ring and cylinders the estimate was within 3 % of the true error against exact series, and every run above 6 % warned. It holds the potential's part of the error only, and is not used under coils. The rotating-sphere example acknowledges it: its −0.61 % from the closed form is two errors that cancel. [3D moving conductors](docs/packages/simcase/em_moving_conductor3d.md).

## 한국어

- `simcase`: **`em.moving_conductor3d`가 풀이 뒤에 움직이는 몸의 손실 중 퍼텐셜이 틀린 부분을 추정하고, 5 %를 넘으면 경고합니다.** `applied_flux_density`만으로 구동하는 문서에서, 몸 위에서 이산 전류에 맞춘 이차 퍼텐셜이 손실 P에서 오차인 부분 G를 덜어 내며, G / (P − G)가 5 %를 넘으면 두께 방향 요소가 둘 이상이어도 `W-MOVING-THIN`이 붙습니다. 요약의 운동 항목은 그것을 `potential_error`로 줍니다. held-out 회전 원판·고리·원통에서 추정은 정확한 급수에 비해 실제 오차의 3 % 안이었고, 6 %를 넘는 실행은 모두 경고했습니다. 퍼텐셜이 낸 오차만 담으며, 코일 아래에서는 쓰지 않습니다. 회전 구 예제는 이를 인정합니다: 닫힌 해에서 −0.61 %인 것은 상쇄되는 두 오차입니다. [3D 이동 도체](packages/simcase/em_moving_conductor3d.md).
