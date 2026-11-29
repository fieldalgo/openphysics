# Fixed

## English

- `simcase`: **Studio 3D: a run record's mesh counts cannot add markup to the page (experimental).**
  - The run page wrote a record's `mesh.nodes` and `mesh.tetrahedra` into the page as given, and the session and project readers took a string there, so an opened file could add elements (an image request, a style, a refresh to another page). The counts are now written as escaped numbers, and a record whose counts are not non-negative integers is refused: *Run 1 of the model3d session is not a thermal-steady3d-run-v1 record.*

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D: 실행 기록의 메시 개수가 페이지에 마크업을 더할 수 없습니다(실험적).**
  - 실행 페이지는 기록의 `mesh.nodes`와 `mesh.tetrahedra`를 받은 그대로 페이지에 썼고, 세션과 프로젝트 읽기는 그 자리에 문자열을 받았으므로, 연 파일이 요소(이미지 요청, 스타일, 다른 페이지로의 새로 고침)를 더할 수 있었습니다. 이제 개수는 이스케이프한 숫자로 쓰이고, 개수가 음이 아닌 정수가 아닌 기록은 거부됩니다: *Run 1 of the model3d session is not a thermal-steady3d-run-v1 record.*

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
