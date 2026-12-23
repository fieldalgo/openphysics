# Added

## English

- `acoustics3d.solve_acoustic_pressure_3d(..., interior_impedances={tag: PerforatedPlate or complex Z})`: perforated plates, screens and other thin layers on named faces inside a tetrahedral mesh, across which the pressure jumps, on linear and ten-node elements, also beside porous absorbers. The result has the power lost in each layer, the Z that was used, and the faces of both sides; its nodes on a layer are doubled. Not with `solver="gmres"` nor inside a PML.

## 한국어

- `acoustics3d.solve_acoustic_pressure_3d(..., interior_impedances={태그: PerforatedPlate 또는 복소 Z})`: 사면체 메시 안쪽의 이름 붙은 면에 놓는 타공판, 막 등 압력이 뛰는 얇은 층. 선형 요소와 10절점 요소에서 쓰며 다공성 흡음재 옆에도 놓습니다. 결과에는 층마다 잃는 파워, 풀이에 쓴 Z, 양쪽의 면이 있고, 층 위의 절점은 둘로 나뉩니다. `solver="gmres"`와 PML 안에서는 쓸 수 없습니다.
