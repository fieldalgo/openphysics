# Changed

## English

- Docs: the measured insulator ladder of `joule.steady3d` states what this release does. With galerkin's steady heat solve working in the reference increment, the three-layer stack at h = 0.8 mm runs at conductivity ratios 1e2 to 1e6, and stops at the electric power balance check from 1e7. At h = 0.5 and 0.4 mm it stops from 1e5. The page said that ratios 1e4 to 1e6 stopped at the heat balance check, which they no longer do. [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#validation).

## 한국어

- 문서: `joule.steady3d`의 절연체 측정이 이 릴리스의 동작을 적습니다. galerkin의 정상 열 풀이가 기준 증분으로 풀게 된 뒤로, h = 0.8 mm의 세 층은 전도도 비 1e2~1e6에서 실행되고 1e7부터 전기 전력 수지 검사에서 멈춥니다. h = 0.5와 0.4 mm에서는 1e5부터 멈춥니다. 페이지는 비 1e4~1e6이 열 수지 검사에서 멈춘다고 적었으나, 이제는 그렇지 않습니다. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#검증).
