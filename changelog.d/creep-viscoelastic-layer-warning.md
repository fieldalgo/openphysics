# Added

## English

- `galerkin`: **the private 3D creep and viscoelasticity solvers say when a bent part is too stiff.** Both use linear tetrahedra only: a clamped bar ten times as long as thick deflects 0.22 of beam theory with one cube-shaped cell through its thickness, 0.79 with four, and 0.45 with eight cells that are each as long as the bar is thick. A `CreepLayerWarning` or `ViscoelasticLayerWarning` now names the part, its cells through and along it and the deflection to expect when that is below 0.86; a part that is not one straight bar or plate is reported without numbers. Both pages open with the table and the advice, 8 cells through and no longer than a quarter of the thickness. Results are unchanged. [Creep](docs/packages/galerkin/creep.md), [viscoelasticity](docs/packages/galerkin/viscoelastic.md).

## 한국어

- `galerkin`: **비공개 3D 크리프·점탄성 풀이기가 굽는 부분이 지나치게 뻣뻣할 때 알립니다.** 둘 다 선형 사면체만 씁니다. 길이가 두께의 10배인 외팔보의 처짐은 두께 방향 정육면체 셀 하나면 보 이론의 0.22배, 네 개면 0.79배이고, 여덟 개라도 셀 길이가 두께와 같으면 0.45배입니다. 예상 처짐이 0.86배보다 작으면 `CreepLayerWarning`이나 `ViscoelasticLayerWarning`이 그 부분, 두께·길이 방향 셀, 예상 처짐을 알립니다. 곧은 막대나 판이 아닌 부분은 수치 없이 알립니다. 두 페이지는 이 표와 권고(두께 방향 8개 이상, 셀 길이는 두께의 4분의 1 이하)로 시작합니다. 결과는 바뀌지 않습니다. [크리프](packages/galerkin/creep.md), [점탄성](packages/galerkin/viscoelastic.md).
