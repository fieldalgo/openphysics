# Fixed

## English

- `simcase.estimate_mesh3d`, `build_thermal3d_mesh` and Studio's check take `mesh.element_size` written `{"value": …, "accept": …}` on the extrude route; they ended in a `TypeError`. `simcase.run` took it before.

## 한국어

- `simcase.estimate_mesh3d`, `build_thermal3d_mesh`와 Studio의 검사가 압출 경로에서 `{"value": …, "accept": …}`로 적은 `mesh.element_size`를 받습니다. 전에는 `TypeError`로 끝났습니다. `simcase.run`은 전에도 받았습니다.
