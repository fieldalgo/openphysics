# Changed

## English

- `galerkin`: **3D explicit dynamics with prescribed displacements given as functions of time runs faster.** Every value of every component went through the full argument checks at every step. A finite Python or NumPy double now passes directly; every other value takes the same checks and errors as before. Results are bit-identical. [3D explicit dynamics](docs/packages/galerkin/explicit_dynamics3d.md).

## 한국어

- `galerkin`: **시간 함수로 변위를 준 3D 양해법 동역학이 더 빨리 돕니다.** 성분마다, 단계마다 값 하나하나가 인자 검사를 모두 거쳤습니다. 이제 유한한 Python·NumPy 배정밀도 수는 바로 통과하고, 그 밖의 값은 이전과 같은 검사와 오류를 거칩니다. 결과는 비트까지 같습니다. [3D 양해법 동역학](packages/galerkin/explicit_dynamics3d.md).
