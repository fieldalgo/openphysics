# Fixed

## English

- `simcase` Studio: **the 3D check no longer says a feature is covered by a cylinder or sphere that takes nothing from it.** Beside cylinders and spheres, `covered_by` (and the tree's *covered in part by …*) listed a later curved feature whenever its bounding box overlapped the earlier feature's box: a box whose corner was 0.13 mm outside a cylinder read *covered in part by 3 (pin)*. A later feature is now listed when the two bodies share volume inside the domain, decided exactly on the model's own numbers: a footprint against the disc (also for a sphere, at the nearest height), and squared distances between cylinders and spheres. Two boxes that overlap only outside the domain no longer list each other on this route either. A trapezoid or polygon extrude beside another prism does not occur on this route today (the engine refuses it beside a cylinder or sphere); the check would refuse such a pair by name rather than answer from bounding boxes. [3D view](docs/packages/simcase/studio_3d.md#what-it-sends-and-answers).

## 한국어

- `simcase` Studio: **3D 확인이 아무것도 가져가지 않는 원통이나 구에 피처가 덮였다고 하지 않습니다.** 원통과 구 옆에서 `covered_by`(그리고 트리의 *covered in part by …*)는 뒤쪽 곡면 피처의 경계 상자가 앞 피처의 상자와 겹치기만 하면 그 피처를 나열했습니다. 모서리가 원통에서 0.13 mm 떨어진 상자가 *covered in part by 3 (pin)*으로 읽혔습니다. 이제 두 몸체가 영역 안에서 부피를 나눠 가질 때만 나열하며, 모델 자신의 숫자로 정확히 판정합니다. 발자국과 원판(구는 가장 가까운 높이에서), 그리고 원통과 구 사이는 거리의 제곱으로 판정합니다. 영역 밖에서만 겹치는 두 상자도 이 경로에서 서로를 나열하지 않습니다. 사다리꼴이나 다각형 압출이 다른 프리즘 옆에 놓이는 경우는 지금 이 경로에 오지 않습니다(엔진이 원통이나 구 옆에서 거부합니다). 온다면 확인은 경계 상자로 답하지 않고 그 쌍을 이름을 밝혀 거부합니다. [3D 보기](packages/simcase/studio_3d.md#보내는-것과-응답).
