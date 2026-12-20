# Changed

## English

- `meshloom`: a [floor repair](docs/packages/meshloom/overview.md#kernel-building-blocks) runs after the other improvement passes. It moves the volume vertices of tetrahedra below q 0.30 or a dihedral angle of 15° (the 3D plan's V9 floors) by a compass search over their stars, and `stats` gains `floor_moves`. Meshes without such a tetrahedron are unchanged bit for bit (C1, C4, C5 and C11 at h = 0.1); `builder.torus(0.2)` changes, from a smallest dihedral angle of 13.7° to 15.0°. The one chord-height mesh below the q floor (the torus at chord height 0.001, q 0.278) reaches 0.341, so all 12 measured chord-height meshes meet the floors.

## 한국어

- `meshloom`: 다른 개선 단계 뒤에 [하한 보수](packages/meshloom/overview.md#커널-구성-요소)를 돌립니다. q 0.30 미만이거나 이면각 15° 미만인 사면체(3D 계획 V9의 하한)의 부피 꼭짓점을 별 위 나침반 탐색으로 옮기고, `stats`에 `floor_moves`가 생깁니다. 그런 사면체가 없는 메시는 비트까지 그대로입니다(h = 0.1의 C1, C4, C5, C11). `builder.torus(0.2)`는 바뀌어 최소 이면각이 13.7°에서 15.0°가 됩니다. q 하한 아래였던 현 높이 메시 하나(현 높이 0.001의 토러스, q 0.278)가 0.341이 되어, 잰 현 높이 메시 12개가 모두 하한을 지킵니다.
