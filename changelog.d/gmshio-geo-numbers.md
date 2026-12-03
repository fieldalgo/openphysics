# Fixed

## English

- `gmshio`: **`geo.Geo` refuses tolerances, mesh sizes and coordinates it cannot use, where they are given.** A `param_eps` of 0.5 or more, or NaN, left every T-junction unsplit: a tiling meshed with a crack along each shared edge, tagged as outer boundary, while the areas still came out right. A negative or NaN `merge_eps` failed later with "internal: point not registered". A zero, negative, NaN or infinite `lc` or `default_lc` was written into the script, numeric strings and booleans were read as coordinates, and a NaN or infinite vertex was reported as a geometry with no extent. `Geo()` now takes `merge_eps` ≥ 0 and `param_eps` in [0, 0.5). `add_region` takes finite real coordinates and an `lc` that is `None` or positive, and `render` checks `default_lc` when a region uses it. Text raises `TypeError` and everything else out of range `ValueError`, both naming the argument, as in the ready-made geometries. Valid input renders the same bytes as before. [gmshio](docs/packages/gmshio/overview.md).

## 한국어

- `gmshio`: **`geo.Geo`가 쓸 수 없는 허용오차·메시 크기·좌표를 받는 자리에서 거부합니다.** `param_eps`가 0.5 이상이거나 NaN이면 T자 접합을 하나도 나누지 않아, 넓이는 맞게 나오면서도 타일링 메시의 공유 변마다 균열이 생기고 그 균열이 바깥 경계로 태그되었습니다. 음수나 NaN `merge_eps`는 나중에 "internal: point not registered"로 실패했습니다. 0·음수·NaN·무한대 `lc`와 `default_lc`가 스크립트에 그대로 쓰였고, 숫자 문자열과 불리언이 좌표로 읽혔으며, NaN이나 무한대 꼭짓점은 크기가 없는 형상이라고 잘못 보고되었습니다. 이제 `Geo()`는 `merge_eps` ≥ 0, `param_eps` ∈ [0, 0.5)를 받습니다. `add_region`은 유한한 실수 좌표와 `None`이거나 양수인 `lc`를 받고, `render`는 영역이 `default_lc`를 쓸 때 이를 검사합니다. 문자열은 `TypeError`, 그 밖의 범위 밖 값은 `ValueError`이며 둘 다 인자 이름을 알려 줍니다. 기본 형상들과 같은 규칙입니다. 올바른 입력은 이전과 같은 바이트를 씁니다. [gmshio](packages/gmshio/overview.md).
