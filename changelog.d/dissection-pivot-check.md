# Changed

## English

- `galerkin`: **the nested-dissection factors are checked without copying them.** Their pivot test reads the pivots only when a condition estimate from three solves says that the matrix may be singular, as the 3D wave solvers already did. It applies to the direct 3D solves of Maxwell's equations, acoustics, eddy currents and piezoelectricity. [3D acoustics](docs/packages/galerkin/acoustics3d.md).

## 한국어

- `galerkin`: **중첩 분할 분해를 복사하지 않고 검사합니다.** 풀이 세 번으로 얻은 조건수 추정이 행렬이 특이할 수 있다고 할 때만 피벗을 읽습니다. 3D 파동 풀이가 이미 쓰던 방식입니다. Maxwell 방정식, 음향, 와전류, 압전의 3D 직접 풀이에 적용됩니다. [3D 음향](packages/galerkin/acoustics3d.md).
