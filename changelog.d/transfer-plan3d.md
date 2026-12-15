# Changed

## English

- `simcase`: **the field-transfer exports are galerkin's public `coupling.transfer3d` under simcase's names.** `interpolate_nodal3d` and `project_density3d` take `outside_distance_limit` (a number or a length per body index) and return galerkin's `Interpolated` and `Conserved`. The new `plan_transfer3d` is galerkin's `plan_transfer`, which locates the target points once for a coupled loop. `simcase.TransferRefused` is galerkin's `TransferRefused`. A uniform field now comes back exactly, as galerkin interpolates. Studio's CAD runs map body names to indices and refuse meshes of different bodies themselves. See [the transfer functions](docs/packages/simcase/thermal_steady3d.md#on-an-existing-mesh).

## 한국어

- `simcase`: **필드 전달 내보내기가 galerkin의 공개 `coupling.transfer3d`를 simcase 이름으로 부르는 것이 됐습니다.** `interpolate_nodal3d`와 `project_density3d`는 `outside_distance_limit`(수 하나나 바디 번호별 길이)을 받고 galerkin의 `Interpolated`와 `Conserved`를 돌려줍니다. 새 `plan_transfer3d`는 galerkin의 `plan_transfer`이며, 결합 반복을 위해 대상 점의 위치를 한 번만 찾습니다. `simcase.TransferRefused`는 galerkin의 `TransferRefused`입니다. galerkin의 보간대로 균일한 필드는 이제 정확히 돌아옵니다. Studio의 CAD 실행은 바디 이름을 번호로 바꾸고 바디가 다른 메시를 스스로 거부합니다. [전달 함수](packages/simcase/thermal_steady3d.md#이미-있는-메시에서)를 보세요.
