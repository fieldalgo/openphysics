# Changed

## English

- CAD worker: **a face that the kernel's tessellation gives no triangle is refused for meshing as a face the worker cannot sample** (`CAD_MESH_UNSUPPORTED`, `params.reason` `surface`, `params.face`), as contract version 6 section 8 defines it. A horn torus (a circle revolved about an axis at its radius) was refused as CAD_REPLAY "face 0 of body3 has no interior point", which named neither the cause nor the face by its reference.

## 한국어

- CAD 작업기: **커널 테셀레이션이 삼각형을 하나도 주지 않는 면은, 메시할 때 작업기가 표본할 수 없는 면으로 거부됩니다**(`CAD_MESH_UNSUPPORTED`, `params.reason` `surface`, `params.face`). 계약 버전 6 8절의 정의를 따릅니다. 혼 토러스(반지름만큼 떨어진 축 둘레로 돌린 원)는 CAD_REPLAY "face 0 of body3 has no interior point"로 거부되어, 원인도 면의 reference도 알려 주지 않았습니다.
