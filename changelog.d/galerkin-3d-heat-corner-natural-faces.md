# Fixed

## English

- `galerkin`: the 3D steady and transient heat solvers accept a flux or convection tag in which some triangles have all three nodes prescribed. Such a triangle can occur where two fixed-temperature faces meet the face, depending on how the mesh splits that corner. Its load reaches only prescribed nodes: it is counted in the reactions and natural heat rates and changes no free temperature. Previously, a tag was refused as soon as one of its triangles had all three nodes prescribed, with *… overlaps a fully prescribed temperature face*. A tag whose every triangle is fully prescribed is still refused. Examples are a flux on a fixed face, or on a face one element across between two fixed faces. The message is *… lies entirely on prescribed-temperature nodes (every face fully prescribed), so it changes no temperature; it needs a face with at least one node that is not fixed*. [3D heat conduction](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin`: 3D 정상·과도 열 해석기가 일부 삼각형의 세 절점이 모두 고정된 열유속·대류 태그를 받아들입니다. 그런 삼각형은 메시가 모서리를 나누는 방식에 따라 고정 온도 면 두 개가 그 면과 만나는 곳에서 생길 수 있습니다. 그 하중은 고정 절점에만 가므로 반력과 자연 경계 열류량에 셈하고 자유 절점의 온도는 바꾸지 않습니다. 전에는 태그의 삼각형 하나라도 세 절점이 모두 고정되면 *… overlaps a fully prescribed temperature face*로 거부했습니다. 모든 삼각형이 완전히 고정된 태그는 여전히 거부합니다. 고정된 면에 준 열유속이나, 고정된 두 면 사이에 요소가 한 겹뿐인 면에 준 열유속이 그런 예입니다. 문구는 *… lies entirely on prescribed-temperature nodes (every face fully prescribed), so it changes no temperature; it needs a face with at least one node that is not fixed*입니다. [3D 열전도](packages/galerkin/thermal3d.md).
