# Changed

## English

- simcase: **CAD document version 16 says how a heat record names a face the mesh gives no triangle** (section 11). `values.outward_w` names it with 0 W, while `field.boundary_faces` and `surface` leave it out. A reader accepts such a key only when its value is exactly 0. A thermal condition on such a face is refused, not lost.

## 한국어

- simcase: **CAD 문서 버전 16이 메시가 삼각형을 주지 않는 면을 열 기록이 어떻게 적는지 말합니다**(11절). `values.outward_w`는 그 면을 0 W로 적고 `field.boundary_faces`와 `surface`에는 없습니다. 읽기는 그 값이 정확히 0일 때만 그런 키를 받아들입니다. 그런 면의 열 조건은 사라지지 않고 거부됩니다.
