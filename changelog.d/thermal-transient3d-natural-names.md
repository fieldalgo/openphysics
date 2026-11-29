# Fixed

## English

- `simcase`: **`thermal.transient3d` takes every boundary name in `inward_heat_flux` and `convection`.** A name that was not a mesh tag (a provenance name such as `domain.z1`, a selection, a builder part such as `via.top`, an extrude side such as `tz.right`) was added as a second tag on faces that kept their own, and galerkin refused the mesh (`exterior faces are tagged more than once`). Those faces are now retagged on a copy of the mesh, as in `joule.steady3d`: `domain.z1` runs bit for bit as `z1`, and a flux on a face without a tag adds q A t to the stored heat within 1e-15–1e-13. A flux or convection on faces that a fixed temperature or another such name holds is refused with `E-CONTRACT` at its path. [Transient 3D heat](docs/packages/simcase/thermal_transient3d.md#keys).

## 한국어

- `simcase`: **`thermal.transient3d`가 `inward_heat_flux`와 `convection`에서 모든 경계 이름을 받습니다.** 메시 태그가 아닌 이름(`domain.z1` 같은 출처 이름, 선택, `via.top` 같은 builder 부분, `tz.right` 같은 extrude 옆면)을 자기 태그를 유지한 면에 두 번째 태그로 붙여서 galerkin이 메시를 거부했습니다(`exterior faces are tagged more than once`). 이제 `joule.steady3d`처럼 메시 사본에서 그 면들의 태그를 다시 붙입니다. `domain.z1`은 `z1`과 비트 단위로 같게 풀리고, 태그가 없는 면의 열유속은 저장 열에 q A t를 1e-15–1e-13 이내로 더합니다. 고정 온도나 다른 열유속·대류 이름이 가진 면의 열유속이나 대류는 그 경로에서 `E-CONTRACT`로 거부합니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#키).
