# Changed

## English

- `galerkin`: **axisymmetric magnetostatic and eddy-current matrices assemble faster.** The integrals of `1/r` over the triangles were computed twice per problem, with a 56-term series for every triangle. They are now computed once, and a triangle stops when its next term is below rounding. Matrices and results are bit-identical. [Axisymmetric eddy currents](docs/packages/galerkin/eddy_current_axisymmetric.md).

## 한국어

- `galerkin`: **축대칭 정자기·와전류 행렬을 더 빨리 조립합니다.** 삼각형 위의 `1/r` 적분을 문제마다 두 번, 모든 삼각형에 56항 급수로 계산했습니다. 이제 한 번만 계산하고, 다음 항이 반올림보다 작아지면 그 삼각형의 합을 멈춥니다. 행렬과 결과는 비트까지 같습니다. [축대칭 와전류](packages/galerkin/eddy_current_axisymmetric.md).
