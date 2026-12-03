# Fixed

## English

- `simcase`: **the geometry reader refuses a list or an object as a component's `dimension` or a feature's `type`.** They were looked up in a set, which raised a TypeError, and Studio answered 500 on the geometry lab and the 3D model routes. They now get the reader's own refusals at their paths: *expected '2d', 'axisymmetric' or '3d'* (`E-VALUE-FORM`) and *… is not a 3d feature; expected one of …*, the value shown as the document writes it (`{"box": true}`, not a Python repr). [Geometry documents](docs/packages/simcase/geometry_document.md).

## 한국어

- `simcase`: **형상 읽기가 구성 요소의 `dimension`이나 피처의 `type`에 온 목록이나 객체를 거부합니다.** 이 값들을 집합에서 찾았기 때문에 TypeError가 났고, Studio는 형상 실험실과 3D 모델 경로에서 500을 답했습니다. 이제 그 경로에서 읽기 자신의 거부를 받습니다: *expected '2d', 'axisymmetric' or '3d'*(`E-VALUE-FORM`), *… is not a 3d feature; expected one of …*. 값은 Python repr이 아니라 문서에 쓴 그대로(`{"box": true}`) 보입니다. [형상 문서](packages/simcase/geometry_document.md).
