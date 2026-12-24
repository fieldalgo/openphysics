# Fixed

## English

- `galerkin`, `simcase`: 3D acoustic and piezoelectric modes no longer skip a mode without a word. Equal rooms that do not touch could lose a copy of a frequency they share, and a square piezoelectric body held on one face a mode of another symmetry; the next higher mode was returned in its place. The modes are now counted, and missing ones found. Answers that were complete keep their bits; the count adds one factorization. [Acoustics](docs/packages/galerkin/acoustics3d.md), [piezoelectricity](docs/packages/galerkin/piezoelectric3d.md).

## 한국어

- `galerkin`, `simcase`: 3D 음향 모드와 압전 모드가 말없이 모드를 건너뛰던 것을 고쳤습니다. 똑같은 공간이 떨어져 있으면 함께 가진 진동수의 사본이, 한 면을 고정한 정사각 압전체에서는 대칭이 다른 모드가 빠지고 그 자리에 다음 모드가 나올 수 있었습니다. 이제 모드 수를 세고 빠진 것을 찾습니다. 온전하던 답은 비트까지 그대로이고, 분해가 한 번 늘어납니다. [음향](packages/galerkin/acoustics3d.md), [압전](packages/galerkin/piezoelectric3d.md).
