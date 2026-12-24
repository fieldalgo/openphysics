# Changed

## English

- `galerkin`, `simcase`: the modes of a compact 3D solid are searched with a factor in a nested-dissection order. A steel cube of 98,304 unknowns takes a third of the time (86 instead of 258 s of processor time); its frequencies change by 1e-13. Thin and slender meshes are solved as before, to the bit. [Structural modes](docs/packages/galerkin/structural_modes3d.md).

## 한국어

- `galerkin`, `simcase`: 덩어리진 3D 고체의 모드를 중첩 분할 순서의 분해로 찾습니다. 미지수 98,304개의 강철 정육면체가 3분의 1의 시간에 끝납니다(프로세서 시간 258초에서 86초로). 진동수는 1e-13만큼 달라집니다. 얇거나 가는 메시는 비트까지 전과 같게 풉니다. [구조 모드](packages/galerkin/structural_modes3d.md).
