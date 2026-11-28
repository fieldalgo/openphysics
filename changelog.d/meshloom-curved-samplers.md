# Added

## English

- meshloom: **the curved surfaces are public samplers to combine with other facets.** `builder.sphere_patch(center, radius, h)` and `builder.cylinder_side((cx, cy), radius, z_levels, h)` return points and outward triangles; the cylinder also returns one ring loop per required height (its ends, the layer planes it crosses), for planar facets there. They are the builders' surfaces bit for bit, with the same guarantees (points the same on every platform, on the surface to rounding, strictly Delaunay on it, to lock). A layer thinner than half a ring spacing raises the cylinder's segments instead of making flat triangles. `builder.sphere_frequency` and `builder.circle_segments` give the builders' counts, and `frequency=` or `segments=` sets them. A cylinder through layer planes and a sphere inside a box mesh with no node added on the curved surface. [Curved inputs](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **곡면을 다른 facet과 조합할 수 있는 공개 샘플러로 냅니다.** `builder.sphere_patch(center, radius, h)`와 `builder.cylinder_side((cx, cy), radius, z_levels, h)`는 점과 바깥을 향한 삼각형을 돌려줍니다. 원통은 반드시 고리가 있어야 할 높이(끝, 관통하는 층 평면)마다 그곳 평면 facet에 쓸 고리 루프도 하나씩 돌려줍니다. builder의 곡면과 비트 단위로 같고 같은 보장을 지킵니다. 모든 플랫폼에서 같은 점, 반올림 범위 안에서 곡면 위, 곡면 위에서 엄격한 Delaunay, 잠금 가능이 그 보장입니다. 고리 간격의 절반보다 얇은 층은 납작한 삼각형을 만드는 대신 원통의 segments를 늘립니다. `builder.sphere_frequency`와 `builder.circle_segments`는 builder가 쓰는 개수를 주고, `frequency=`나 `segments=`로 정할 수 있습니다. 층 평면을 관통하는 원통과 상자 속 구가 곡면에 노드를 더하지 않고 메시됩니다. [곡면 입력](packages/meshloom/overview.md).
