# Changed

## English

- `meshloom`: a [floor repair](docs/packages/meshloom/overview.md#kernel-building-blocks) runs after the other improvement passes. It moves the volume vertices of tetrahedra below q 0.30 or a dihedral angle of 15° (the 3D plan's V9 floors) by a compass search over their stars, and `stats` gains `floor_moves`. Meshes without such a tetrahedron are unchanged bit for bit (C1, C4, C5 and C11 at h = 0.1); `builder.torus(0.2)` changes, from a smallest dihedral angle of 13.7° to 15.0°. The chord-height field is now `min(h, √6/4·s + 0.3·d)` (new constant `builder.CIRCUMRADIUS_PER_EDGE`), and a chord-height torus gets enough circles around its axis for about equilateral triangles (`builder.TORUS_RING_SPACING`). Together these raise the 12 measured chord-height meshes from mean q 0.763–0.778 to 0.816–0.847 with about twice the tetrahedra.

## 한국어

- `meshloom`: 다른 개선 단계 뒤에 [하한 보수](packages/meshloom/overview.md#커널-구성-요소)를 돌립니다. q 0.30 미만이거나 이면각 15° 미만인 사면체(3D 계획 V9의 하한)의 부피 꼭짓점을 별 위 나침반 탐색으로 옮기고, `stats`에 `floor_moves`가 생깁니다. 그런 사면체가 없는 메시는 비트까지 그대로입니다(h = 0.1의 C1, C4, C5, C11). `builder.torus(0.2)`는 바뀌어 최소 이면각이 13.7°에서 15.0°가 됩니다. 현 높이 장은 이제 `min(h, √6/4·s + 0.3·d)`이고(새 상수 `builder.CIRCUMRADIUS_PER_EDGE`), 현 높이 토러스는 거의 정삼각형이 되도록 축 둘레 원을 더 받습니다(`builder.TORUS_RING_SPACING`). 둘이 함께 잰 현 높이 메시 12개의 평균 q를 0.763–0.778에서 0.816–0.847로 올리고, 사면체는 약 두 배가 됩니다.
