# Added

## English

- `galerkin`: **the private 3D creep and viscoelasticity solvers say when a thin layer that bends is too stiff.** Both use linear tetrahedra only, and a cantilever ten times as long as thick deflects 0.22, 0.50, 0.79 and 0.90 of beam theory with 1, 2, 4 and 8 cells through its thickness. They now issue a `CreepLayerWarning` or a `ViscoelasticLayerWarning`, naming the layer and its cells, when a layer at least 5 times as long as thick bends with fewer than 8 cells through it. The numbers stand at the top of both pages. Results are unchanged. [Creep](docs/packages/galerkin/creep.md), [viscoelasticity](docs/packages/galerkin/viscoelastic.md).

## 한국어

- `galerkin`: **비공개 3D 크리프·점탄성 풀이기가 굽는 얇은 층이 지나치게 뻣뻣할 때 알립니다.** 둘 다 선형 사면체만 쓰며, 길이가 두께의 10배인 외팔보의 처짐은 두께 방향 셀이 1, 2, 4, 8개일 때 보 이론의 0.22, 0.50, 0.79, 0.90배입니다. 길이가 두께의 5배 이상인 층이 셀 8개 미만으로 굽으면 층과 셀 수를 적은 `CreepLayerWarning`이나 `ViscoelasticLayerWarning`을 냅니다. 이 수치를 두 페이지 맨 위에 적었습니다. 결과는 바뀌지 않습니다. [크리프](packages/galerkin/creep.md), [점탄성](packages/galerkin/viscoelastic.md).
