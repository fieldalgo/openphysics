# Fixed

## English

- simcase: **every warning of the large-displacement frame engine is a diagnostic.** In `mechanics.frame_large_displacement3d`, critical-point indicators that changed under load control raise `W-CRITICAL-POINT-PASSED` at `path.load_factors[k]`, a critical point the engine could not place raises `W-CRITICAL-POINT-UNPLACED` at `path` (its bracket is in the summary's `critical_points[k].bracket`), and any other engine text raises `W-FRAME-ENGINE` word for word (134 codes). The page says that long arc-length steps can change branch, and to limit `maximum` and compare two step sizes. `W-PATH-JUMP` says that the converged state lies on another branch only when the engine's secant check reports the jump; for the increment ratio alone it says that the step may have jumped (note topic `possible_jump`). [Large-displacement 3D frames](docs/packages/simcase/frame_large_displacement3d.md).

## 한국어

- simcase: **대변위 골조 엔진의 경고는 모두 진단이 됩니다.** `mechanics.frame_large_displacement3d`에서 하중 제어 중 바뀐 임계점 지표는 `path.load_factors[k]`에서 `W-CRITICAL-POINT-PASSED`를, 엔진이 위치를 정하지 못한 임계점은 `path`에서 `W-CRITICAL-POINT-UNPLACED`를(구간은 요약의 `critical_points[k].bracket`), 그 밖의 엔진 글은 그대로 `W-FRAME-ENGINE`을 냅니다(코드 134개). 쪽은 긴 호장법 단계가 다른 가지로 옮겨 갈 수 있으니 `maximum`을 제한하고 두 단계 크기를 비교하라고 말합니다. `W-PATH-JUMP`는 엔진의 할선 검사가 건너뜀을 보고할 때만 수렴한 상태가 다른 가지에 있다고 말하고, 증분 비율만 있으면 단계가 건너뛰었을 수 있다고 말합니다(노트 주제 `possible_jump`). [대변위 3D 골조](packages/simcase/frame_large_displacement3d.md).
