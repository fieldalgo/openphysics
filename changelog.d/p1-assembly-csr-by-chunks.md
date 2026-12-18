# Changed

## English

- `galerkin`: **large P1 matrices are assembled straight into CSR.** Above 131,072 tetrahedra the P1 elastic stiffness and `assembly3d`'s P1 stiffness and mass (so the steady 3D heat conductance) build their pattern from the tetrahedra's edges and add the element matrices a chunk of 65,536 tetrahedra at a time, without the COO list of 16 or 144 entries per tetrahedron and its copy. The matrices keep the COO route's pattern, index type and type and agree with it within 1e-14 of the largest entry; the entries are added in another order, so they are not equal bit for bit. Up to 131,072 tetrahedra nothing changes. [Assembly memory](docs/packages/galerkin/elasticity3d.md#assembly-memory).

## 한국어

- `galerkin`: **큰 P1 행렬을 곧바로 CSR로 조립합니다.** 사면체가 131,072개를 넘으면 P1 탄성 강성과 `assembly3d`의 P1 강성·질량(따라서 정상 3D 열의 전도 행렬)이 사면체 모서리로 패턴을 만들고 요소 행렬을 사면체 65,536개씩 더합니다. 사면체마다 16개 또는 144개 성분을 담은 COO 목록과 그 사본은 만들지 않습니다. 행렬의 패턴·인덱스형·형식은 COO 경로와 같고 값은 가장 큰 성분의 1e-14 안에서 같습니다. 더하는 순서가 달라 비트까지 같지는 않습니다. 사면체 131,072개까지는 바뀌는 것이 없습니다. [조립 메모리](packages/galerkin/elasticity3d.md#조립-메모리).
