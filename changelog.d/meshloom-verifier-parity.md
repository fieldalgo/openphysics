# Changed

## English

- meshloom: **the CDT verifier takes a face's sides from the orientation its two tetrahedra already passed, and finds segment pieces among the tetrahedron edges through a table of the pieces.** It no longer makes two orientation tests per face or sorts every edge. On the synthetic fan input at 3e5 faces the verifier falls from 11.5 to 8.5 s in one profiled run. It accepts and rejects the same meshes with the same messages.

## 한국어

- meshloom: **CDT 검증기는 면의 양쪽을 두 사면체가 이미 통과한 방향 판정에서 얻고, 선분 조각은 조각 표로 사면체 모서리에서 찾습니다.** 면마다 하던 방향 판정 두 번과 모든 모서리 정렬을 하지 않습니다. 면 3e5개 합성 fan 입력에서 검증기가 11.5 s에서 8.5 s로 줄었습니다(프로파일 한 번). 같은 메시를 같은 메시지로 받아들이고 거부합니다.
