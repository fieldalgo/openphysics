# Changed

## English

- `simcase`: **`plan_transfer3d` takes `moves` (`"interpolate"`, `"conserve"` or `"both"`), galerkin's `plan_transfer` selector, and Studio's CAD runs plan each pair of meshes for its one kind of transfer.** A plan locates only what it moves and refuses exactly as `interpolate_nodal3d` or `project_density3d` alone would: a conservative transfer is no longer refused for a target node beyond the limit when its quadrature points are within it. See [the transfer functions](docs/packages/simcase/thermal_steady3d.md#on-an-existing-mesh).

## 한국어

- `simcase`: **`plan_transfer3d`가 galerkin `plan_transfer`의 선택자 `moves`(`"interpolate"`, `"conserve"`, `"both"`)를 받고, Studio의 CAD 실행은 메시 쌍마다 그 쌍의 한 가지 전달만 계획합니다.** 계획은 옮길 것의 위치만 찾고, `interpolate_nodal3d`나 `project_density3d` 하나만 쓸 때와 똑같이 거부합니다. 보존 전달은 적분점이 한계 안이면 대상 절점이 한계를 넘는다는 이유로 더는 거부되지 않습니다. [전달 함수](packages/simcase/thermal_steady3d.md#이미-있는-메시에서)를 보세요.
