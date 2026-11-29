# Added

## English

- `simcase.mesh3d_route(document, component=None)` returns `"meshloom"`, `"builder"` or `"extrude"`: the route that meshes a `3d` component. It reads the parsed geometry only, with no estimate and no meshing, so it answers when the estimate is refused. `estimate_mesh3d` and the 3D kinds use the same rule. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- `simcase.mesh3d_route(document, component=None)`가 `3d` 구성 요소를 메시할 경로, `"meshloom"`, `"builder"`, `"extrude"`를 돌려줍니다. 추정도 메시도 없이 해석한 형상만 읽으므로 추정이 거부되어도 답합니다. `estimate_mesh3d`와 3D 종류가 같은 규칙을 씁니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#사용).
