# Changed

## English

- meshloom: **boundary recovery, the CDT verifier and the region stage of `mesh_plc` find the tetrahedra on each face by sorting the faces once**, not by filling a hash map that holds a list per face. On the synthetic fan input at 3e5 faces these stages fall from 80 to 28 s (one profiled run). Meshes are unchanged.

## 한국어

- meshloom: **`mesh_plc`의 경계 복원, CDT 검증기, 영역 단계는 각 면에 붙은 사면체를 면을 한 번 정렬해서 찾습니다.** 그동안은 면마다 목록을 담는 해시 맵을 채웠습니다. 면 3e5개 합성 fan 입력에서 이 단계들이 80 s에서 28 s로 줄었습니다(프로파일 한 번). 메시는 같습니다.
