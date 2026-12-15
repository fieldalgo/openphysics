# Fixed

## English

- `galerkin`: **a uniform field moves between tetrahedral meshes bit for bit.** `interpolate_p1` and `TransferPlan.interpolate` evaluate the P1 interpolant as v0 + Σ λ_i (v_i − v0), so a constant comes back exactly; the plain Σ λ_i v_i was an ulp off at some nodes, which gave a structure at its stress-free temperature a rounding-size thermal strain. Other fields change by at most 4e-16 of their largest value.

## 한국어

- `galerkin`: **균일한 장은 사면체 메시 사이에서 비트까지 그대로 옮겨집니다.** `interpolate_p1`과 `TransferPlan.interpolate`가 P1 보간을 v0 + Σ λ_i (v_i − v0)로 계산해 상수가 정확히 돌아옵니다. 그냥 Σ λ_i v_i는 일부 절점에서 1 ulp 어긋나, 무응력 온도의 구조물에 반올림 크기의 열변형을 주었습니다. 다른 장은 최댓값의 4e-16 이하로만 바뀝니다.
