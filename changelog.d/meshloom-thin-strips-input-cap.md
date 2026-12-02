# Changed

## English

- meshloom: **the thin-strip refusal compares its estimate with the point cap computed from the input when a size is given.** With `h` (a number, region sizes or a field) and `max_points=0`, the cap is 20·V/h³ + 200·A/h² + 100·n₀ (between 1,000 and 5,000,000) with h the smallest size given, V the volume of the input points' bounding box, A the facet area and n₀ the input points, instead of 5,000,000. A thin strip that needs more points than that ends with `RefineError` ("thin strips: …", "(max_points, derived from the size)") before boundary recovery instead of refining until the time limit. Refinement's own cap is unchanged; with no size, or a given `max_points`, the refusal is as before. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **크기가 주어지면 얇은 띠 거부가 어림을 입력으로 계산한 점 상한과 비교합니다.** `h`(수, 영역별 크기, 필드)가 있고 `max_points=0`이면 상한은 5,000,000 대신 20·V/h³ + 200·A/h² + 100·n₀(1,000과 5,000,000 사이)입니다. h는 주어진 가장 작은 크기, V는 입력 점들의 경계 상자 부피, A는 facet 면적, n₀는 입력 점 수입니다. 그보다 많은 점이 필요한 얇은 띠는 시간 한도까지 세분화하지 않고 경계 복원 전에 `RefineError`("thin strips: …", "(max_points, derived from the size)")로 끝납니다. 세분화 자체의 상한은 그대로이고, 크기가 없거나 `max_points`를 주면 거부는 전과 같습니다. [meshloom](packages/meshloom/overview.md).
