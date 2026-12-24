# Added

## English

- simcase: **`mechanics.frame_large_displacement3d` warns when an arc-length path's own states contradict its limit points.** After the path the kind reads the stored states (no solve): a state between two placed limit points with its load factor outside theirs, or past the last limit on the wrong side of it, or a load factor that turns with no change of the critical-point indicators, gives `W-LIMIT-POINT-CONTRADICTED` at `physics.<e>.path`, once, naming the first state. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase: **`mechanics.frame_large_displacement3d`가 호장법 경로의 자기 상태가 극한점과 어긋나면 경고합니다.** 경로가 끝나면 이 종류는 저장된 상태만 읽습니다(풀이 없음). 자리 잡은 두 극한점 사이의 상태가 그 두 하중 계수를 벗어나거나, 마지막 극한점 뒤에서 반대편으로 넘어가거나, 임계점 지표가 바뀌지 않았는데 하중 계수가 방향을 바꾸면 `physics.<e>.path`에 `W-LIMIT-POINT-CONTRADICTED`를 한 번, 첫 상태를 이름 지어 냅니다. [대변위 골조](packages/simcase/frame_large_displacement3d.md).
