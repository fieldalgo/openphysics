# Changed

## English

- Studio's 3D card "Via in a layer stack (3D heat)" meshes its via at 4 µm (a `mesh.controls` entry), the rest at 40 µm as before. At 40 µm alone its peak was 1127.33 K, a rise about 8 % below a converged solve (1196 to 1197 K), and the mesh check of `thermal.steady3d` warned. With the control the peak is 1177.65 K, about 2 % low, with no warning: 9,816 tetrahedra for 6,774. The 3D tutorial and the workspace page quote the new values.

## 한국어

- Studio의 3D 카드 "Via in a layer stack (3D heat)"은 비아를 4 µm(`mesh.controls` 항목)로, 나머지는 전처럼 40 µm로 나눕니다. 40 µm만으로는 최고 온도가 1127.33 K로 수렴한 풀이(1196–1197 K)보다 상승이 약 8 % 낮았고 `thermal.steady3d`의 메시 검사가 경고했습니다. 제어가 있으면 최고 온도 1177.65 K, 약 2 % 낮고 경고가 없습니다. 사면체 6,774개 대신 9,816개입니다. 3D 튜토리얼과 작업 공간 쪽은 새 값을 인용합니다.
