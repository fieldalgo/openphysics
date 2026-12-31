# Added

## English

- Studio CAD: **natural frequencies of a part or assembly (version 17), Studio's part.** The study panel offers *Natural frequencies* with the number of modes (6 by default, 1 to 40), the element order, the bodies and the mesh; a new study starts at second order where that fits. Before a run it says which bodies lack Young's modulus, Poisson's ratio or density (and Materials marks those fields), which bodies have no support, that pressure and force take no part, that a symmetry plane leaves only the symmetric modes and that a separated contact transfers nothing. The result lists the modes with their effective masses along x, y and z, and draws the chosen mode's shape on the part, coloured by its relative displacement from 0 to 1, still or moving, saying that the size of the motion is not a result; the motion stops when the view is hidden and is not offered under reduced motion. The table saves as CSV, and the run's export menu offers the server's MSH, VTU and XDMF with every mode; a sweep shows each frequency by its place in the list. The server's solve and the version 17 reader come separately. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- Studio CAD: **부품이나 조립체의 고유 진동수(버전 17), Studio 쪽.** 스터디 패널에 *고유 진동수*가 생기며, 모드 개수(기본 6, 1~40), 요소 차수, 바디, 메시를 받습니다. 새 스터디는 맞으면 2차로 시작합니다. 실행 전에 영률, 푸아송 비, 밀도가 없는 바디(재료는 그 칸을 표시함), 지지가 없는 바디, 압력과 힘이 쓰이지 않는다는 것, 대칭면은 대칭 모드만 남긴다는 것, 분리된 접촉은 아무것도 전하지 않는다는 것을 알립니다. 결과는 모드와 x, y, z 축의 유효 질량을 나열하고, 고른 모드의 모양을 부품 위에 상대 변위(0~1)로 색칠해 정지나 움직임으로 그리며, 움직임의 크기가 결과가 아니라고 말합니다. 움직임은 보기가 가려지면 멈추고, 움직임 줄이기 설정에서는 제공하지 않습니다. 표는 CSV로 저장하고, 실행의 내보내기 메뉴는 모든 모드를 담은 서버의 MSH, VTU, XDMF를 제공하며, 훑기는 각 진동수를 목록의 순서로 보입니다. 서버의 풀이와 버전 17 읽기는 따로 옵니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
