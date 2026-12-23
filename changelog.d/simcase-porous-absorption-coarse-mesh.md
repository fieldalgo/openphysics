# Fixed

## English

- `simcase`: the warning of a pressure-driven `absorption` boundary whose normal velocity is uneven also names a mesh too coarse for that velocity, and advises to refine it or to drive the boundary with `outward_normal_velocity`. It said that the sound was not a plane wave, which was false on a coarse mesh.

## 한국어

- `simcase`: 압력으로 구동한 `absorption` 경계의 법선 속도가 고르지 않을 때의 경고가 그 속도에 비해 거친 메시도 원인으로 들고, 메시를 줄이거나 경계를 `outward_normal_velocity`로 구동하라고 안내합니다. 거친 메시에서도 평면파가 아니라고만 하던 것은 틀린 설명이었습니다.
