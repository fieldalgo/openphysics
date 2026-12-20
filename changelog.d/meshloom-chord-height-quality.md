# Changed

## English

- `meshloom`: the [chord-height](docs/packages/meshloom/overview.md#curved-surfaces-to-a-chord-height) field is now `min(h, √6/4·s + 0.3·d)` (new constant `builder.CIRCUMRADIUS_PER_EDGE`): the mesher bounds circumradius, and a regular tetrahedron of edge `s` has circumradius √6/4·`s`. A chord-height torus gets enough circles around its axis for about equilateral triangles (`builder.TORUS_RING_SPACING`). Together they raise the 12 measured chord-height meshes from mean q 0.763–0.778 to 0.816–0.847, with about twice the tetrahedra. Without `chord_height` nothing changes.

## 한국어

- `meshloom`: [현 높이](packages/meshloom/overview.md#현-높이로-맞춘-곡면) 장은 이제 `min(h, √6/4·s + 0.3·d)`입니다(새 상수 `builder.CIRCUMRADIUS_PER_EDGE`). 메셔는 외접 반지름을 제한하고, 변이 `s`인 정사면체의 외접 반지름은 √6/4·`s`입니다. 현 높이 토러스는 거의 정삼각형이 되도록 축 둘레 원을 더 받습니다(`builder.TORUS_RING_SPACING`). 둘이 함께 잰 현 높이 메시 12개의 평균 q를 0.763–0.778에서 0.816–0.847로 올리고, 사면체는 약 두 배가 됩니다. `chord_height`가 없으면 바뀌는 것이 없습니다.
