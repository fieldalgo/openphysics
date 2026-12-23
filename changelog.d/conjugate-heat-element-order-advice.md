# Changed

## English

- `galerkin`: **the conjugate heat pages say what quadratic elements give.** Beside `element_order`: at equal unknowns they were faster, smaller and more accurate in all ten cases measured, and `temperature` then also holds the edge midpoints. The default stays linear. The reference of the square-duct cases, 3.091, is 0.12 % above the series value 3.08738; the verdicts stand. [Conjugate heat transfer in 3D](docs/packages/galerkin/conjugate_heat3d.md#validation).

## 한국어

- `galerkin`: **공액 열전달 페이지에 2차 요소의 이득을 적었습니다.** `element_order` 옆에, 미지수 수가 같으면 측정한 열 경우 모두에서 더 빠르고 작고 정확했으며 그때 `temperature`에 변 중점도 들어간다고 적었습니다. 기본값은 1차 그대로입니다. 정사각 덕트 사례의 기준값 3.091은 급수 값 3.08738보다 0.12 % 높으며 판정은 그대로입니다. [3D 공액 열전달](packages/galerkin/conjugate_heat3d.md#검증).
