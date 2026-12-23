# Fixed

## English

- `simcase` Studio: **the effective index searched near does not carry over to the next file opened.** In a closed window, an index entered under *Modes to return* stayed when another model was opened, whose next run then searched near it. The choice is now saved with the model, in the model file, the browser draft and the session, and Undo covers it. Such a model file is version 10, which an earlier Studio refuses. A model without the choice is saved as before, and files of versions 7 to 9 read as before. [Closed-window search](docs/packages/simcase/workspace.md).
- `simcase` Studio: entering the same width of a rectangle again no longer rounds its left edge to 1e-6 nm.
- `simcase` Studio: **the reason given for an accepted value goes with its ply.** After plies of a plate were moved or removed, the reason could be on another ply in the checked and saved document. In every list a reason now follows its item, or is dropped with a message when the item cannot be told. The 3D page also lists what the check warns of. [Accepted values](docs/packages/simcase/studio_3d.md).

## 한국어

- `simcase` Studio: **어느 유효 굴절률 근처를 찾으라는 값이 다음에 연 파일로 넘어가지 않습니다.** 닫힌 창에서 *Modes to return*에 넣은 굴절률이 다른 모델을 열어도 남아, 그 모델의 다음 풀이가 그 값 근처를 찾았습니다. 이제 이 선택은 모델과 함께 모델 파일, 브라우저 초안, 세션에 저장되고, 실행 취소로 되돌릴 수 있습니다. 이런 모델 파일은 버전 10이며 이전 Studio는 열지 않습니다. 이 선택이 없는 모델은 전처럼 저장하고, 버전 7–9 파일은 전처럼 읽습니다. [닫힌 창 탐색](packages/simcase/workspace.md).
- `simcase` Studio: 사각형의 너비에 같은 값을 다시 넣어도 왼쪽 가장자리가 1e-6 nm로 반올림되지 않습니다.
- `simcase` Studio: **받아들인 값의 이유가 제 겹을 따라갑니다.** 판의 겹을 옮기거나 지우면 이유가 다른 겹에 붙은 채 확인되고 저장될 수 있었습니다. 이제 모든 목록에서 이유가 제 항목을 따라가고, 항목을 가릴 수 없으면 떼고 그렇게 말합니다. 3D 화면은 확인에서 나온 경고도 보여 줍니다. [경고를 받아들인 값](packages/simcase/studio_3d.md).
