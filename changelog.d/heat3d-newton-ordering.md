# Changed

## English

- `galerkin`: **3D heat solves with radiation, natural convection or a temperature-dependent conductivity factor 2 to 3 times faster.** Their Newton matrices are factored with a symmetric ordering, without pivoting where the matrix is symmetric positive definite and with threshold pivoting for a conductivity model. On 35,904 nodes a radiating solve went from 49 to 18 s and from 0.72 to 0.52 GB, one with a conductivity model from 63 to 32 s. Results change by rounding (at most `1.1e-14` of the largest value in five compared cases, more with a large conductivity ratio or a very thin layer, where a problem at the edge of a tolerance can also be refused or solved differently). Solves with `enclosure_radiation` and transient solves with a conductivity model are unchanged. [3D heat](docs/packages/galerkin/thermal3d.md).

## 한국어

- `galerkin`: **복사, 자연대류, 온도에 따른 열전도율이 있는 3D 열 풀이의 분해가 2~3배 빨라집니다.** Newton 행렬을 대칭 순서로 분해합니다. 대칭 양의 정부호인 행렬은 피벗 없이, 열전도율 모델은 문턱 피벗으로 합니다. 절점 35,904개에서 복사 풀이가 49초에서 18초로, 0.72 GB에서 0.52 GB로 줄었고, 열전도율 모델이 있는 풀이는 63초에서 32초로 줄었습니다. 결과는 반올림만큼 바뀝니다(견준 다섯 경우에서 가장 큰 값의 `1.1e-14` 이하. 전도도의 비가 크거나 층이 아주 얇으면 더 바뀌고, 허용오차의 문턱에 걸린 문제는 거부가 달라질 수 있습니다). `enclosure_radiation`이 있는 풀이와 열전도율 모델이 있는 과도 풀이는 그대로입니다. [3D 열](packages/galerkin/thermal3d.md).
