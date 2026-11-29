# Added

## English

- `meshine`: **`shapes.corner_graded`, a size function graded toward singular corners.** It returns `h (d/length)^mu` with `mu = 1 - alpha/order` (`alpha` the singular exponent, one or one per corner), capped at `h` and floored where the size equals the distance. With `domain=`, the floor is at least 1e-6 of the extent. Without corners it gives the uniform mesh. The unresolved-point `MeshingError` now also states Qhull's limit: a crowd of points closer than about 1e-7 of the extent cannot be separated. It gives the smallest size to keep (1e-6 of the extent), without changing any mesh. The returned function carries `.floor`, to compare with `mesh.edge_lengths().min()` when refinement stops short silently. `benchmarks/qhull_resolution.py` measures the limit with scipy alone. [Corner-graded sizes](docs/packages/meshine/overview.md#corner-graded-sizes).

## 한국어

- `meshine`: **특이 모서리로 등급을 준 크기 함수 `shapes.corner_graded`.** `h (d/length)^mu`(`mu = 1 - alpha/order`, `alpha`는 특이 지수로 값 하나 또는 모서리마다 하나)를 돌려줍니다. 상한은 `h`이고, 하한은 크기가 거리와 같아지는 곳입니다. `domain=`을 주면 하한이 extent의 1e-6 이상이 됩니다. 모서리가 없으면 균일 메시를 줍니다. 해결 불가 점 `MeshingError`는 이제 Qhull의 한계도 말합니다. extent의 약 1e-7보다 가까이 몰린 점들은 분리할 수 없습니다. 지켜야 할 가장 작은 크기(extent의 1e-6)를 알려 주며, 어떤 메시도 바꾸지 않습니다. 돌려받은 함수는 `.floor`를 지니므로, 세분화가 조용히 못 미친 채 멈췄을 때 `mesh.edge_lengths().min()`과 비교할 수 있습니다. `benchmarks/qhull_resolution.py`가 scipy만으로 이 한계를 잽니다. [모서리 등급 크기](packages/meshine/overview.md#모서리-등급-크기).
