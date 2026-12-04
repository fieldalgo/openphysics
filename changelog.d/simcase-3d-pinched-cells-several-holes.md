# Fixed

## English

- `simcase`: **3D components whose cells touch at vertices beside other holes, refused until now, are answered.** A slab around two extrudes that touch at one vertex, with two or more further extrudes on it, was refused by `build_mesh3d`, `estimate_mesh3d` and `display_complex3d` with "internal: a pinched face of the complex has no triangulation": a hole's bridge could end on the wrong occurrence of a vertex that an earlier bridge already used, cross an earlier bridge, or enter a hole loop that passes through a vertex twice at the wrong one of its occurrences. A bridge now lies in the interior angle of the occurrence it uses at both of its ends and crosses no earlier bridge. On the full corpus, 380 previously refused documents now form. All previously formed test documents retain their complex digests. [3D engine](docs/packages/simcase/geometry_engine3d.md#what-it-builds).

## 한국어

- `simcase`: **다른 구멍 옆에서 셀이 꼭짓점으로 닿아 지금까지 거부되던 3D 구성 요소에 답합니다.** 한 꼭짓점에서 닿는 두 압출을 둘러싼 슬래브 위에 압출이 둘 이상 더 있으면 `build_mesh3d`, `estimate_mesh3d`, `display_complex3d`가 "internal: a pinched face of the complex has no triangulation"으로 거부했습니다. 구멍의 다리가, 앞선 다리가 이미 쓴 꼭짓점의 잘못된 자리에 닿거나, 앞선 다리를 가로지르거나, 한 꼭짓점을 두 번 지나는 구멍 고리에 두 자리 중 잘못된 자리로 들어갈 수 있었습니다. 이제 다리는 양 끝 모두에서 자기가 쓰는 자리의 안쪽 각 안에 놓이고 앞선 다리를 가로지르지 않습니다. 전체 입력 집합에서 이전에 거부된 문서 380개를 이제 만들 수 있습니다. 이전에도 만들어진 시험 문서에서는 복합체 다이제스트가 같습니다. [3D 엔진](packages/simcase/geometry_engine3d.md#만드는-것).
