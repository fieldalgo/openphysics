# Changed

## English

- `simcase` tests: **the Studio 3D Regions box's close rules are tested as behaviour.** Escape on the open box closes it and focuses its summary, other keys and a closed box do nothing, and a press outside the open box closes it. The decisions are pure functions (`regionsKeyAction`, `regionsPressAction`) that the view acts on, so the node test checks each case instead of the page's source text. Studio behaves as before. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase` 테스트: **Studio 3D Regions 상자를 닫는 규칙을 동작으로 시험합니다.** 열린 상자에서 Escape를 누르면 닫히고 요약에 초점이 가며, 다른 키나 닫힌 상자에서는 아무 일도 없고, 열린 상자 밖을 누르면 닫힙니다. 이 판단은 보기가 따르는 순수 함수(`regionsKeyAction`, `regionsPressAction`)이므로, node 테스트가 페이지 소스 글 대신 경우마다 확인합니다. Studio의 동작은 그대로입니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
