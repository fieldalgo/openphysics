# Added

## English

- `simcase`: **`TransferPlan3D` moves fields repeatedly between the same two meshes, locating the target points once, and nodal interpolation is exact for a uniform field.** `interpolate(values)` and `project(density)` return what `interpolate_nodal3d` and `project_density3d` return, bit for bit. Both interpolations now compute the P1 value relative to the tetrahedron's first vertex, `v₀ + Σ λᵢ (vᵢ − v₀)`. The plain sum of the four vertices, `Σ λᵢ vᵢ`, could return a uniform temperature an ulp off, which strained a structure at its stress-free temperature and failed its work check. See [the transfer functions](docs/packages/simcase/thermal_steady3d.md#on-an-existing-mesh).

## 한국어

- `simcase`: **`TransferPlan3D`가 같은 두 메시 사이에서 대상 점의 위치를 한 번만 찾고 필드를 되풀이해 옮기며, 절점 보간은 균일한 필드에서 정확합니다.** `interpolate(values)`와 `project(density)`는 `interpolate_nodal3d`, `project_density3d`와 비트까지 같은 값을 돌려줍니다. 두 보간 모두 이제 P1 값을 사면체의 첫 꼭짓점 기준으로 `v₀ + Σ λᵢ (vᵢ − v₀)`처럼 계산합니다. 네 꼭짓점을 그대로 더하는 `Σ λᵢ vᵢ`는 균일한 온도를 ulp만큼 어긋나게 돌려줄 수 있었고, 그러면 응력 없는 온도의 구조물에 변형이 생겨 일 검사에 실패했습니다. [전달 함수](packages/simcase/thermal_steady3d.md#이미-있는-메시에서)를 보세요.
