# Fixed

## English

- `simcase`: nine refusals of 2D and axisymmetric heat region documents that come after meshing (a boundary without mesh edges, two temperatures at one node, a part without a fixed temperature, two entries on one edge, and others) now carry the document path in `DocumentError.path`, not only in the message. The messages and codes are unchanged.

## 한국어

- `simcase`: 2D와 축대칭 열 영역 문서를 메시한 뒤에 나오는 거부 아홉 가지(메시 변이 없는 경계, 한 절점의 두 온도, 고정 온도가 없는 부분, 한 변의 두 항목 등)가 이제 메시지뿐 아니라 `DocumentError.path`에도 문서 경로를 담습니다. 메시지와 코드는 그대로입니다.
