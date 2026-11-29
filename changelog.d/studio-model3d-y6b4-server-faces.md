# Changed

## English

- `simcase`: **Studio 3D takes a named selection's faces from the server's check (experimental).**
  - The faces a named selection lights, counts, lists and checks for duplicates are `/api/model3d/check`'s `selections[].entries`. The page resolves a name itself only where the check has no entry (a plain boundary key, or the builder and extrude routes).
  - While a check is running, the page shows no count (*Checking the faces…*).

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D가 이름 있는 선택의 면을 서버 검사에서 가져옵니다(실험적).**
  - 이름 있는 선택이 밝히고, 세고, 나열하고, 중복을 검사하는 면은 `/api/model3d/check`의 `selections[].entries`입니다. 검사에 항목이 없는 곳(단순 경계 키, 또는 builder와 extrude 경로)에서만 페이지가 이름을 직접 풉니다.
  - 검사가 도는 동안 페이지는 개수를 보이지 않습니다(*Checking the faces…*).

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
