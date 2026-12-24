# Changed

## English

- `galerkin`, `simcase`: **3D steady current flow solves faster.** Its matrix is symmetric positive definite and is now factored with a symmetric ordering, as 3D steady heat already is: on cubes of 14,375 and 33,759 unknowns the factorization takes 1.8 to 2.7 times less time. Results change by rounding only, at most `1e-13` of each array's largest value in the compared problems. Refusals are unchanged.

## 한국어

- `galerkin`, `simcase`: **3D 정상 전류를 더 빨리 풉니다.** 행렬이 대칭 양의 정부호라 3D 정상 열처럼 이제 대칭 순서로 분해합니다. 미지수 14,375개와 33,759개인 정육면체에서 분해 시간이 1.8~2.7배 줄었습니다. 결과는 반올림만큼만 바뀌고, 비교한 문제에서 배열마다 가장 큰 값의 `1e-13` 이하입니다. 거부는 그대로입니다.
