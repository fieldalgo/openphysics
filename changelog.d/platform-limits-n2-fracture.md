# Changed

## English

- docs: **the 3D geometry engine and 2D fracture pages record why N2 and the fracture cross-check fail on macOS and Windows.** N2 draws different triangles from Linux's for 10 of its 28 documents on macOS and 9 on Windows, with the same vertex and triangle counts and vertices that differ only in their last bits (at most 8.9e-17 of the domain diagonal; recorded after the fact from a diagnostic run). The fracture disc mesh has 25,174 nodes on macOS and 25,075 on Windows against 25,083 on Linux. The tests are unchanged. [3D geometry engine, platform limits](docs/packages/simcase/geometry_engine3d.md#platform-limits).

## 한국어

- docs: **3D 형상 엔진과 2D 파괴 문서에 N2와 파괴 교차 검증이 macOS·Windows에서 실패하는 까닭을 기록합니다.** N2는 문서 28개 중 macOS 10개, Windows 9개에서 Linux와 다른 삼각형을 그립니다. 정점 수와 삼각형 수는 같고 정점은 마지막 비트만 다릅니다(영역 대각선의 8.9e-17 이하, 진단 실행으로 사후 기록). 파괴 원판 메시는 절점이 macOS 25,174개, Windows 25,075개로 Linux의 25,083개와 다릅니다. 시험은 바꾸지 않았습니다. [3D 형상 엔진, 플랫폼 한계](packages/simcase/geometry_engine3d.md#플랫폼-한계).
