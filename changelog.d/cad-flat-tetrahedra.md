# Fixed

## English

- Studio CAD: **models with a layer much thinner than the element size are no longer refused for flat tetrahedra in most cases.** Where the mesher leaves tetrahedra of no volume (`CAD_MESH_QUALITY` `sliver`), the server now removes them, by replacing the tetrahedra round an edge or by adding a node where two diagonals cross, and runs every check again. Faces, contacts and the floor of 10⁻¹² do not change, and a mesh that already passed is not touched. A quarter of a chip package with a 0.1 mm attach layer meshes at all of 15 sizes from 0.25 to 3 mm (before: 4) and the whole package at 7 of 10 (before: none). The mesh statistics give `flat_removed`, the edge removals and the nodes added.

## 한국어

- Studio CAD: **요소 크기보다 훨씬 얇은 층이 있는 모델이 납작한 사면체 때문에 거부되는 일이 크게 줄었습니다.** 메셔가 부피 없는 사면체를 남기면(`CAD_MESH_QUALITY` `sliver`), 이제 서버가 한 변을 둘러싼 사면체들을 바꾸거나 두 대각선이 만나는 곳에 절점을 넣어 그것을 없애고 모든 검사를 다시 합니다. 면, 접촉, 10⁻¹² 하한은 바뀌지 않고, 이미 통과하던 메시는 건드리지 않습니다. 0.1 mm 접착층이 있는 칩 패키지의 1/4 모델은 0.25–3 mm의 15개 크기 모두에서(전에는 4개), 전체 패키지는 10개 중 7개에서(전에는 0개) 메시됩니다. 메시 통계의 `flat_removed`가 변을 없앤 횟수와 넣은 절점 수를 알려 줍니다.
