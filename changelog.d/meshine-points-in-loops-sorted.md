# Changed

## English

- `meshine`: **the point-in-region test sorts the points by height once and gives every boundary edge only the points in its height range**, instead of testing every edge against every point; the crossing is the same floating-point expression, so every answer and every mesh is the same. Measured on Linux with one thread, interleaved best of three, on 44 SIPI template cross-sections (12 templates, two levels, with and without a corner size): `generate` is 1.12 times faster at the median (0.93–1.23). Checked: the answer equals the old edge-by-edge scan on 300 random point sets and polygons (half on an integer lattice, with points on vertices and edges); the meshes of 178 SIPI template cases (the 72 templates at the default size with and without a corner size, and 34 finer ones) have the same SHA-256 as before, and four cases above the point cap raise the same error; the meshine tests pass. Not checked: other operating systems, numpy or scipy versions. [How meshine works](docs/packages/meshine/overview.md#how-it-works).

## 한국어

- `meshine`: **영역 내부 점 판정이 점을 높이로 한 번 정렬하고 경계 변마다 그 높이 범위의 점만 봅니다.** 모든 변을 모든 점과 비교하지 않으며, 교차 계산은 같은 부동소수점 식이라 판정과 메시가 모두 같습니다. Linux 1스레드, 교차 실행 3회 최소, SIPI 템플릿 단면 44개(템플릿 12개, 두 수준, 모서리 크기 유무) 측정: `generate`가 중앙값 1.12배(0.93–1.23) 빨라졌습니다. 검사: 무작위 점 집합과 다각형 300개(절반은 정수 격자, 꼭짓점·변 위의 점 포함)에서 이전 변별 탐색과 판정이 같고, SIPI 템플릿 178사례(기본 크기의 템플릿 72개 × 모서리 크기 유무, 더 촘촘한 34개)의 메시 SHA-256이 이전과 같으며, 점 상한을 넘는 4사례는 같은 오류를 냅니다. meshine 시험이 통과합니다. 미검증: 다른 운영체제, numpy·scipy 버전. [meshine 동작 방식](packages/meshine/overview.md#동작-방식).
