# Fixed

## English

- `galerkin`: explicit 3D contact between two bodies (`SurfacePair3D`) needs far less memory at its start on a mesh much finer in one place. The search tests its candidate pairs a million at a time instead of in one table: for two balls of 73,384 tetrahedra the process peaks at 0.24 GB instead of 2.24 GB, for 128,790 at 0.25 GB instead of 5.25 GB, in about the same time. The pairs and their order are the same.

## 한국어

- `galerkin`: 두 물체의 명시적 3D 접촉(`SurfacePair3D`)이 한곳만 아주 촘촘한 메시에서 시작할 때 메모리를 훨씬 적게 씁니다. 후보 쌍을 표 하나에 모두 담지 않고 백만 개씩 나누어 검사합니다. 사면체 73,384개인 두 공에서 프로세스의 최대 메모리가 2.24 GB에서 0.24 GB로, 128,790개에서는 5.25 GB에서 0.25 GB로 줄었고 시간은 거의 같습니다. 찾는 쌍과 차례는 그대로입니다.
