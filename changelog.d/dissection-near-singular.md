# Fixed

## English

- `galerkin`: **Beside a resonance the nested-dissection factor gives way to the previous one.** Without this, the faster order of the 3D acoustic, Maxwell, piezoelectric and eddy-current solvers could pass the singularity test at an undamped acoustic resonance where the previous factor is refused, and return pressures of 1e13 Pa and more. A system whose reciprocal condition number is estimated below 1e-12 is now factored with partial pivoting, as before the change, and refused or solved exactly as then. [3D acoustics](docs/packages/galerkin/acoustics3d.md).

## 한국어

- `galerkin`: **공진 바로 옆에서는 중첩 분할 대신 이전 분해를 씁니다.** 이것이 없으면 3D 음향, Maxwell, 압전, 와전류 풀이의 빠른 순서가 감쇠 없는 음향 공진에서 특이 검사를 통과해, 이전 분해라면 거부할 문제에 1e13 Pa 이상의 압력을 돌려줄 수 있었습니다. 조건수의 역수가 1e-12보다 작다고 어림되는 계는 이제 바꾸기 전처럼 부분 피벗으로 분해하고, 그때와 똑같이 거부하거나 풉니다. [3D 음향](packages/galerkin/acoustics3d.md).
