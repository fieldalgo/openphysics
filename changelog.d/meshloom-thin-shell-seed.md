# Fixed

## English

- meshloom: **`builder.nested_spheres` seeds a thin shell inside it.** Each shell's region point now lies on a ray through a vertex that every sphere shares, so it is between the shell's two surfaces however thin the shell; on +x it fell outside a shell thinner than the facets' sagitta and `generate3d` raised `RegionError` (two seeds in one region). Shells that meshed before give the same mesh. [meshloom builders](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **`builder.nested_spheres`가 얇은 껍질의 seed를 껍질 안에 둡니다.** 각 껍질의 영역 점이 모든 구가 공유하는 꼭짓점을 지나는 반직선 위에 놓여, 껍질이 아무리 얇아도 두 면 사이에 있습니다. 전에는 +x 위에 두어 facet의 처짐(sagitta)보다 얇은 껍질 밖으로 나갔고 `generate3d`가 `RegionError`(한 영역에 seed 둘)를 냈습니다. 전에 메시가 되던 껍질은 같은 메시를 냅니다. [meshloom builder](packages/meshloom/overview.md).
