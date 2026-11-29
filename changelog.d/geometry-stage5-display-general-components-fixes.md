# Fixed

## English

- `simcase`: **`display_shapes3d` sections list the regions a plane on a feature coordinate meets** (stage 5, slice 5-display review). A section exactly on an interface, on a feature's own face or on the domain boundary dropped a region whose faces were all split there (a box through a layer interface, two boxes of one region side by side); a region is now listed where the closed plane meets it in a set of positive area, as on the prism route, and a plane tangent to a cylinder or sphere still lists nothing there. [Display of general cylinders and spheres](docs/packages/simcase/geometry_engine3d.md#display-of-general-cylinders-and-spheres-slice-5-display).

## 한국어

- `simcase`: **`display_shapes3d` 단면이 피처 좌표에 놓인 평면이 만나는 영역을 나열**(5단계 슬라이스 5-display 리뷰). 경계면, 피처 자신의 면, 도메인 경계에 정확히 놓인 단면은 면이 모두 거기서 나뉜 영역(층 경계면을 지나는 상자, 나란한 한 영역의 두 상자)을 빠뜨렸습니다. 이제 프리즘 경로처럼 닫힌 평면이 영역과 넓이가 양인 집합에서 만나면 나열하며, 원통이나 구에 접하는 평면은 여전히 거기서 아무것도 나열하지 않습니다. [일반 원통과 구의 표시](packages/simcase/geometry_engine3d.md#일반-원통과-구의-표시슬라이스-5-display).
