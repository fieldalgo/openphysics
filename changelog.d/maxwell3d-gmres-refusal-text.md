# Changed

## English

- `galerkin`: **the refusal of an unconverged 3D Maxwell `solver="gmres"` no longer suggests a resonance.** It gives the iterations, the relative residual and the number of free edges, says that no field is returned and that the cause was not determined, and points to the direct solve with its measured memory. [Driven 3D electric field, iterative solver](docs/packages/galerkin/maxwell3d.md#iterative-solver-gmres).

## 한국어

- `galerkin`: **수렴하지 않은 3D Maxwell `solver="gmres"`의 거부 문구가 더는 공진을 원인으로 내세우지 않습니다.** 반복 수, 상대 잔차, 자유 변의 수를 알리고, 장을 돌려주지 않으며 원인은 밝히지 못했다고 말하고, 측정한 메모리와 함께 직접 풀이를 권합니다. [구동 3D 전기장, 반복 풀이](packages/galerkin/maxwell3d.md#반복-풀이gmres).
