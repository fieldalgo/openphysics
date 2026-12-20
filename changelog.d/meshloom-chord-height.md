# Added

## English

- `meshloom`: [curved surfaces to a chord height](docs/packages/meshloom/overview.md#curved-surfaces-to-a-chord-height): `chord_height` on the curved builders samples spheres, cylinder vias and the new `builder.torus` / `torus_patch` so that the surface stays within that distance of its triangles, with a field that grades the interior from the surface to `h`; volume and area errors fall as the chord height. Of the registered quality floors, mean q ≥ 0.80 and smallest dihedral angle ≥ 15° hold on the 12 measured meshes; smallest q ≥ 0.30 holds on 11 and is not met on one torus mesh (0.278), recorded with its number. Without `chord_height` the output is unchanged.

## 한국어

- `meshloom`: [현 높이로 맞춘 곡면](packages/meshloom/overview.md#현-높이로-맞춘-곡면): 곡면 builder의 `chord_height`가 구, 원통 비아, 새 `builder.torus` / `torus_patch`를 곡면과 삼각형 사이 거리가 그 값 안이 되게 표본화하고, 내부를 곡면에서 `h`까지 등급 짓는 장을 함께 줍니다. 부피·면적 오차는 현 높이에 비례해 줄어듭니다. 등록한 품질 하한 중 평균 q ≥ 0.80과 최소 이면각 ≥ 15°는 잰 12개 메시에서 지켜집니다. 최소 q ≥ 0.30은 11개에서 지켜지고, 토러스 메시 하나(0.278)에서는 미충족이며 수치와 함께 기록합니다. `chord_height`가 없으면 출력은 그대로입니다.
