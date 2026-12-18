# Fixed

## English

- CAD worker: **sampling a face for meshing also splits a triangle whose centroid lies farther from the surface than the curve tolerance**, measured as `deviation_mm` measures it, by bisecting its longest side. On a surface curved the same way in both directions a triangle whose sides are all within the tolerance could still bulge past it: a spindle torus (R 3, r 5, the part beside the axis) at curve tolerance 0.01 mm reported a deviation of 1.041 times the tolerance; it now reports 0.998 times. The tolerance and the eight-round limit are unchanged, and none of the 517 recorded mesh requests changes.

## 한국어

- CAD 작업기: **메시용 표본에서, 무게중심이 곡선 허용오차보다 면에서 멀리 떨어진 삼각형도 가장 긴 변을 나누어 쪼갭니다.** 거리는 `deviation_mm`과 같은 방식으로 잽니다. 두 방향으로 같은 쪽으로 휜 면에서는 세 변이 모두 허용오차 안이어도 삼각형이 그 밖으로 부풀 수 있었습니다. 방추 토러스(R 3, r 5, 축 옆 부분)는 곡선 허용오차 0.01 mm에서 편차가 허용오차의 1.041배였고, 이제 0.998배입니다. 허용오차와 8라운드 한도는 그대로이며, 기록된 메시 요청 517개 중 바뀌는 것은 없습니다.
