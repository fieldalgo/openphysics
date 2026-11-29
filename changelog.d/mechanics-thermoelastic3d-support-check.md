# Added

## English

- `simcase`: **check a `mechanics.thermoelastic3d` document's supports on a mesh without solving.**
  - `simcase.thermoelastic3d_supports(document, mesh)` gives the displacement components each support holds (all three for a fixed support, the face normal for a roller).
  - `simcase.check_thermoelastic3d_supports(document, mesh)` also refuses supports that leave the body free to move or turn, with `simcase.run`'s code, path and words.

  [Usage](docs/packages/simcase/mechanics_thermoelastic3d.md#supports).

## 한국어

- `simcase`: **`mechanics.thermoelastic3d` 문서의 지지를 풀지 않고 메시에서 확인합니다.**
  - `simcase.thermoelastic3d_supports(document, mesh)`는 지지마다 잡는 변위 성분을 줍니다(고정 지지는 세 성분, roller는 면의 법선).
  - `simcase.check_thermoelastic3d_supports(document, mesh)`는 물체가 움직이거나 돌 수 있게 두는 지지도 `simcase.run`과 같은 코드, 경로, 문구로 거절합니다.

  [사용법](packages/simcase/mechanics_thermoelastic3d.md#지지).
