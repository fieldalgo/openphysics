# Fixed

## English

- `build_mesh3d` meshes a regular via array whose cylinders cover every fixed interior-point candidate of a region (a 3 × 3 or 5 × 5 array with a diameter above about 0.36 of the pitch). These arrays used to end with "internal: no interior point found". When the fixed candidates fail, the route now searches the gaps between neighbouring cylinders and then the region itself, exactly and within a stated bound. A region too thin to find within that bound is refused with a code and a path. Documents that meshed before keep their mesh bit for bit. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#general-cylinders-and-spheres-slice-5).

## 한국어

- 원통이 한 영역의 고정 내부점 후보를 모두 덮는 규칙적인 비아 배열(지름이 피치의 약 0.36보다 큰 3 × 3, 5 × 5 배열)을 `build_mesh3d`가 메시합니다. 이런 배열은 전에 "internal: no interior point found"로 끝났습니다. 이제 고정 후보가 실패하면, 이웃한 원통 사이의 틈을 찾고 이어서 영역 자체를 정해진 한도 안에서 정확하게 찾습니다. 그 한도 안에서 찾을 수 없을 만큼 얇은 영역은 코드와 경로를 밝혀 거부합니다. 전에 메시되던 문서의 메시는 비트 단위로 그대로입니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#일반-원통과-구슬라이스-5).
