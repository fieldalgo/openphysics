# Added

## English

- simcase: **fatigue life of a surface crack** — `results.crack_growth` grows its depth and its length along the surface at rates of their own (Newman and Raju's method). You give the factor on K at the surface, `surface_growth_ratio`. K there is extrapolated from inside, and the run also gives the life with it 5 % lower and higher and without the factor. [Surface cracks](docs/packages/simcase/crack_life.md#surface-cracks).

## 한국어

- simcase: **표면 균열의 피로 수명** — `results.crack_growth`가 깊이와 표면을 따른 길이를 저마다의 속도로 키웁니다(Newman–Raju의 방법). 표면의 K에 곱하는 수 `surface_growth_ratio`는 직접 적습니다. 표면의 K는 안쪽에서 외삽하고, 이 값을 5 % 낮추고 높인 수명과 보정하지 않은 수명도 함께 냅니다. [표면 균열](packages/simcase/crack_life.md#표면-균열).
