# Changed

## English

- `galerkin`, `simcase`: **natural frequencies and buckling of plates and shells, and adaptive 3D heat, factor their matrix faster.** These matrices are symmetric positive definite and now use a symmetric ordering: about 5 times less factorization time on shells of 23,700 and 25,500 unknowns, about 2 times on the adaptive 3D heat solves. A whole shell solve takes about a quarter less time. Results change by rounding. On new problems judged against extended-precision references, frequencies, load factors, mode shapes and temperatures are either closer to the reference than before or within a hundredth of the documented accuracy. Refusals are unchanged. Buckling of solids and nonlinear magnetostatics keep the previous factorization: they did not meet the same test.

## 한국어

- `galerkin`, `simcase`: **판과 셸의 고유진동수와 좌굴, 적응 3D 열이 행렬을 더 빨리 분해합니다.** 이 행렬들은 대칭 양의 정부호라 이제 대칭 순서로 분해합니다. 미지수 23,700개와 25,500개인 셸에서 분해 시간이 약 5분의 1로, 적응 3D 열에서 약 절반으로 줄었습니다. 셸 풀이 전체로는 약 4분의 1이 줄었습니다. 결과는 반올림만큼 바뀝니다. 새 문제를 확장 정밀도의 참값과 견주면 진동수, 하중 계수, 모드 모양, 온도가 전보다 참값에 가깝거나 문서가 약속한 정확도의 100분의 1 안입니다. 거부는 그대로입니다. 입체의 좌굴과 비선형 정자기는 같은 시험을 채우지 못해 전의 분해를 씁니다.
