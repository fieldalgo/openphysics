# Changed

## English

- `simcase`: **Studio 3D: the face helpers' tests read the server's recorded check answers (experimental).**
  - `tests/simcase/studio_model3d_y6b.cjs` read hand-written faces, one of them with a face id the server does not give (`via.x0` as 30; the server's is 9). It now reads the server's `/api/model3d/check` answers for card 1, card 2, the lone layers document and each edited document a test uses, recorded by `tests/simcase/model3d_check_answers.py`, and a test asserts that each recorded answer still equals the server's.
  - The browser check of the lit faces also counts pick-colour pixels from the view where the face is seen.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D: 면 도우미의 테스트가 서버의 기록된 검사 응답을 읽습니다(실험적).**
  - `tests/simcase/studio_model3d_y6b.cjs`는 손으로 쓴 면을 읽었고, 그중 하나는 서버가 주지 않는 면 id였습니다(`via.x0`을 30으로; 서버는 9). 이제 카드 1, 카드 2, 단독 layers 문서와 테스트가 쓰는 편집한 문서마다 서버의 `/api/model3d/check` 응답을 읽으며, 이는 `tests/simcase/model3d_check_answers.py`가 기록하고, 한 테스트가 기록한 응답마다 아직 서버의 것과 같은지 확인합니다.
  - 밝힌 면의 브라우저 검사는 면이 보이는 시점에서 고른 색의 픽셀도 셉니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
