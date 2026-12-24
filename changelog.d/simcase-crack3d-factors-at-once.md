# Changed

## English

- `simcase`: `mechanics.crack3d` factors at once wherever it may factor (up to 140,000 unknowns), without first trying an iteration that seldom converges at a crack front and then took more time than the factor. K changes at rounding level in documents of 10,000 unknowns and more that the iteration used to solve.

## 한국어

- `simcase`: `mechanics.crack3d`는 분해가 허용되는 크기(미지수 140,000개까지)에서 곧바로 분해합니다. 전에는 균열 앞에서 좀처럼 수렴하지 않는 반복 풀이를 먼저 했고, 그 시간이 분해보다 길었습니다. 반복이 풀어 내던 미지수 10,000개 이상의 문서에서는 K가 반올림 수준에서 바뀝니다.
