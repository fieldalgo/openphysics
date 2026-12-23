# Changed

## English

- `galerkin`, `simcase`: **plates solve faster.** The stiffness of the Reissner–Mindlin and laminated plates is symmetric positive definite and is now factored with a symmetric ordering: a laminated plate of 68,485 unknowns factors about five times faster with a third of the fill. Results change by rounding only: in the compared problems with a span up to `1e5` times the thickness, by at most `1e-13` of each array's largest value, as much as between two BLAS kernels. Refusals are unchanged, and shells are solved as before.

## 한국어

- `galerkin`, `simcase`: **판을 더 빨리 풉니다.** Reissner–Mindlin 판과 적층판의 강성 행렬은 대칭 양의 정부호라 이제 대칭 순서로 분해합니다. 미지수 68,485개인 적층판에서 분해가 약 다섯 배 빨라지고 채움은 3분의 1로 줄었습니다. 결과는 반올림만큼만 바뀝니다. 폭이 두께의 `1e5`배까지인 비교 문제에서 배열마다 가장 큰 값의 `1e-13` 이하이고, BLAS 핵 둘 사이의 차이와 같은 크기입니다. 거부는 그대로이고, 셸은 전과 같이 풉니다.
