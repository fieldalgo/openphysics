# Changed

## English

- `simcase` tests: **a 3D card's fixed note is pinned to the server.** The layer-stack card's Library note, *Preset: heat source 1e12 W/m³ in Si (top) (4 W)*, is a fixed text. A test now runs the unedited card and checks that the run's *Total heat source*, rounded to the digits the note shows, equals the note's 4 W, so the text cannot drift from the preset. The note describes the card, not the model a project holds after edits. Studio behaves as before. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase` 테스트: **3D 카드의 고정 메모를 서버 값에 묶습니다.** 층 스택 카드의 Library 메모 *Preset: heat source 1e12 W/m³ in Si (top) (4 W)*는 고정된 글입니다. 이제 테스트가 편집하지 않은 카드를 실행해, 메모가 보이는 자릿수로 반올림한 실행의 *Total heat source*가 메모의 4 W와 같은지 확인하므로 글이 프리셋과 어긋날 수 없습니다. 메모는 카드를 설명하며, 편집 뒤 프로젝트가 가진 모델을 설명하지 않습니다. Studio의 동작은 그대로입니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
