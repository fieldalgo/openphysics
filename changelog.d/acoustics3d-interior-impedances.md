# Added

## English

- `acoustics3d.solve_acoustic_pressure_3d(..., interior_impedances={tag: PerforatedPlate or complex Z})`: perforated plates, screens and other thin layers on named faces inside a tetrahedral mesh, across which the pressure jumps, on linear and ten-node elements, also beside porous absorbers. The result has the power lost in each layer, the Z that was used, and the faces of both sides, with side 1 the same side all over a connected piece whatever the windings given; its nodes on a layer are doubled. A layer that ends in the gas needs small cells at its rim: about 1/30 of its size for 1 % of the power it takes. Not with `solver="gmres"` nor inside a PML.

## 한국어

- `acoustics3d.solve_acoustic_pressure_3d(..., interior_impedances={태그: PerforatedPlate 또는 복소 Z})`: 사면체 메시 안쪽의 이름 붙은 면에 놓는 타공판, 막 등 압력이 뛰는 얇은 층. 선형 요소와 10절점 요소에서 쓰며 다공성 흡음재 옆에도 놓습니다. 결과에는 층마다 잃는 파워, 풀이에 쓴 Z, 양쪽의 면이 있습니다. 주어진 감김과 관계없이 이어진 조각 전체에서 1번 쪽은 같은 쪽입니다. 층 위의 절점은 둘로 나뉩니다. `solver="gmres"`와 PML 안에서는 쓸 수 없습니다. 기체 안에서 끝나는 층은 가장자리의 요소가 작아야 합니다. 잃는 파워를 1 %까지 구하려면 층 크기의 약 1/30이 필요합니다.
