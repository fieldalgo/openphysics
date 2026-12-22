# Added

## English

- `galerkin`: **the linear control of the 3D piezoelectric quadratic patch now fails as it should.** On the registered regular mesh linear tetrahedra were exact by accident, so the control showed nothing. On a mesh with displaced interior nodes, registered before it was run, the ten-node solve stays exact (3.8e-15) and the linear one is off by 2.7e-3. No solver changes. [3D piezoelectricity](docs/packages/galerkin/piezoelectric3d.md#validation).

## 한국어

- `galerkin`: **3D 압전 2차 패치의 선형 요소 대조가 이제 제대로 틀립니다.** 등록한 규칙적인 메시에서는 선형 사면체가 우연히 정확해서 대조가 아무것도 보여 주지 못했습니다. 내부 절점을 옮긴 메시(실행 전 등록)에서 10절점 풀이는 정확하고(3.8e-15) 선형 풀이는 2.7e-3 틀립니다. 풀이는 바뀌지 않습니다. [3D 압전](packages/galerkin/piezoelectric3d.md#검증).
