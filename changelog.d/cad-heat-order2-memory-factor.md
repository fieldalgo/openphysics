# Changed

## English

- simcase: **The second-order CAD steady heat run is estimated before meshing at 1.2 times its count**: CAD document version 16 section 28.5 takes its memory at 1.2 times the counted tetrahedra, as for a first-order structure solved once, so its line stops no mesh within the element limit at the default 8,192 MB; the check after meshing is unchanged.

## 한국어

- simcase: **2차 CAD 정상 열 실행을 메시 전에 셈의 1.2배로 추정합니다**: CAD 문서 버전 16의 28.5절이, 한 번 푸는 1차 구조처럼, 그 메모리를 센 사면체의 1.2배로 잡으므로 기본 8,192 MB에서 그 선은 요소 한도 안의 어떤 메시도 막지 않습니다. 메시 뒤의 확인은 그대로입니다.
