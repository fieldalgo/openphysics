# Changed

## English

- `simcase`: the named conductivity-ratio refusal of `joule.steady3d` applies from a ratio of 1e6 instead of 1e3, and its words say "above about 1e6". After the galerkin heat-balance fix the three-layer stack runs at ratios 1e2 to 1e6 (current equal to the series formula to ≤ 1.8e-15, power-balance spread ≤ 4.6e-11) and fails galerkin's electric power balance from 1e7 to 1e20; the band test checks 1e7 and 1e10 (was 1e5 and 1e10). [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#validation).

## 한국어

- `simcase`: `joule.steady3d`의 전도도 비 거부가 비 1e3 대신 1e6부터 적용되고, 문구가 "above about 1e6"이 됩니다. galerkin 열 수지 수정 뒤 세 층은 비 1e2~1e6에서 실행되고(전류가 직렬 공식과 ≤ 1.8e-15, 전력 수지 차이 ≤ 4.6e-11) 1e7~1e20에서 galerkin 전기 전력 수지를 통과하지 못합니다. 구간 검사는 1e7과 1e10을 봅니다(이전 1e5와 1e10). [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#검증).
