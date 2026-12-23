# Changed

## English

- `galerkin`: **large 3D elastic and thermoelastic solves need less memory, with the same numbers bit for bit.** The iteration no longer keeps extra copies of the stiffness matrix's index arrays, the free block is selected in one pass, and strain and stress are computed 65,536 tetrahedra at a time. The heat iteration shares the first of these ([details](docs/packages/galerkin/elasticity3d.md#solve-and-stress-memory)).

## 한국어

- `galerkin`: **큰 3D 탄성·열탄성 풀이가 메모리를 덜 쓰며, 숫자는 비트까지 같습니다.** 반복법이 강성 행렬 인덱스 배열의 사본을 따로 갖지 않고, 자유 블록을 한 번에 골라내며, 변형률과 응력을 사면체 65,536개씩 계산합니다. 첫째는 열 반복법에도 적용됩니다([자세히](packages/galerkin/elasticity3d.md#풀이와-응력의-메모리)).
