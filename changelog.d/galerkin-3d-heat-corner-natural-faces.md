# Fixed

## English

- `galerkin`: the 3D steady and transient heat solvers accept a flux or convection face whose corner triangles have all three nodes prescribed. This happens where two fixed-temperature faces meet the face. Such a triangle's load reaches only prescribed nodes: it is counted in the reactions and natural heat rates and changes no free temperature. Previously, fixed temperatures on two adjacent faces with a flux or convection on a third were refused with *… overlaps a fully prescribed temperature face*. A condition whose every triangle is fully prescribed, such as a flux on a fixed face, is still refused: *… lies entirely on prescribed-temperature nodes (every face fully prescribed), so it changes no temperature; put the condition on a face that is not fixed*. [3D heat conduction](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin`: 3D 정상·과도 열 해석기가 모서리 삼각형의 세 절점이 모두 고정된 열유속·대류 면을 받아들입니다. 고정 온도 면 두 개가 그 면과 만나는 곳에서 생깁니다. 그런 삼각형의 하중은 고정 절점에만 가므로 반력과 자연 경계 열류량에 셈하고 자유 절점의 온도는 바꾸지 않습니다. 전에는 이웃한 두 면에 고정 온도를, 세 번째 면에 열유속이나 대류를 주면 *… overlaps a fully prescribed temperature face*로 거부했습니다. 모든 삼각형이 완전히 고정된 조건(고정된 면에 준 열유속 등)은 여전히 *… lies entirely on prescribed-temperature nodes (every face fully prescribed), so it changes no temperature; put the condition on a face that is not fixed*로 거부합니다. [3D 열전도](packages/galerkin/thermal3d.md).
