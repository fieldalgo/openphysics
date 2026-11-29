# Added

## English

- The 3D view draws general z cylinders and spheres among boxes and slab layers (stage 5, slice 5-display; experimental). `display_shapes3d` draws a component's exact curved complex, which `evaluate3d` and `display_complex3d` now return. Each display face is the complex face of the same index, so mesh face ids match. Studio's check reports every feature's coverage from exact volumes. Mesh and Run work for these components. A section through a builder cylinder or sphere at an exactly tangent plane no longer lists its region. [Display of general cylinders and spheres](docs/packages/simcase/geometry_engine3d.md#display-of-general-cylinders-and-spheres-slice-5-display).

## 한국어

- 3D 보기가 상자와 판 층 사이의 일반 z 원통과 구를 그립니다(5단계 슬라이스 5-display, 실험 단계). `display_shapes3d`는 구성 요소의 정확한 곡면 구성을 그리며, 이제 `evaluate3d`와 `display_complex3d`가 그 구성을 돌려줍니다. 표시 면은 같은 색인의 구성 면이므로 메시의 면 id가 맞습니다. Studio의 검사는 정확한 부피로 모든 피처의 덮임을 답합니다. 이런 구성 요소에서 Mesh와 Run이 동작합니다. builder 원통이나 구에 정확히 접하는 평면의 단면은 더 이상 그 영역을 나열하지 않습니다. [일반 원통과 구의 표시](packages/simcase/geometry_engine3d.md#일반-원통과-구의-표시슬라이스-5-display).
