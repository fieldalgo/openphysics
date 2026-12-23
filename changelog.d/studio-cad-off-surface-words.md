# Changed

## English

- `simcase`: **a mesh refused because a face's edge lies off its surface says so.** A `CAD_MESH_UNSUPPORTED` `surface` refusal with `cause` `off_surface` now names the edge's faces and the distance, says that a smaller or larger mesh size does not change it, and suggests a curve tolerance above that distance or a repair of the body, where it told the user to try a larger size. [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- `simcase`: **면의 모서리가 곡면에서 떨어져 메시가 거부되면 그렇게 말합니다.** `cause`가 `off_surface`인 `CAD_MESH_UNSUPPORTED` `surface` 거부는 이제 크기를 키워 보라고 하지 않고, 그 모서리의 면들과 거리를 알리며, 메시 크기를 줄이거나 키워도 달라지지 않는다고 말하고, 그 거리보다 큰 곡선 허용오차나 바디 수리를 권합니다. [CAD 지원](packages/simcase/cad_support.md).
