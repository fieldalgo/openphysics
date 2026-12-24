# Fixed

## English

- `simcase`: **an element size of a 2D shape written `{"value": …, "accept": …}` ended the reader in a `TypeError`.** It is read as the plain size, and `Document.exact`, `pm`, `degrees` and `authored` find a value written so at its own path. The text summary of some kinds named such a value `None`.
- `simcase.estimate_mesh3d`, `build_thermal3d_mesh` and Studio's check take `mesh.element_size` written `{"value": …, "accept": …}` on the extrude route; they ended in a `TypeError`. `simcase.run` took it before. A size of the wrong form in a plain dictionary is refused at its key; it was a `TypeError` too.
- Studio: **2D steady and transient heat and Joule heating documents with regions failed after the solve when `mesh.element_size` was written so** ("summary mesh disagrees with the result"). They run as with the plain size. The 3D flow page offers a coarser size for one written so.

## 한국어

- `simcase`: **2D 모양의 요소 크기를 `{"value": …, "accept": …}`로 쓰면 문서 읽기가 `TypeError`로 끝났습니다.** 이제 크기만 쓴 것과 같이 읽습니다. `Document.exact`, `pm`, `degrees`, `authored`도 그렇게 쓴 값을 제 경로에서 찾습니다. 몇몇 종류의 글 요약은 그런 값을 `None`이라고 적었습니다.
- `simcase.estimate_mesh3d`, `build_thermal3d_mesh`와 Studio의 검사가 압출 경로에서 `{"value": …, "accept": …}`로 적은 `mesh.element_size`를 받습니다. 전에는 `TypeError`로 끝났습니다. `simcase.run`은 전에도 받았습니다. 그냥 사전에 형식이 틀린 크기를 적으면 그 키에서 거부합니다. 이것도 전에는 `TypeError`였습니다.
- Studio: **영역이 있는 2D 정상·과도 열과 줄 발열 문서는 `mesh.element_size`를 이렇게 쓰면 풀이가 끝난 뒤 실패했습니다**(«summary mesh disagrees with the result»). 이제 크기만 쓴 것과 같이 실행됩니다. 3D 유동 화면도 이렇게 쓴 크기에 더 성긴 크기를 권합니다.
