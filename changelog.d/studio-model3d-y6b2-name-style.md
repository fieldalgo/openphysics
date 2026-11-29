# Changed

## English

- `simcase`: **Studio 3D fills a picked face's boundary name in the model's own style (experimental).**
  - When the model already names a boundary by a domain-side tag (card 1's `z0`) and the picked face carries a tag no other face carries, Use for → Fixed temperature and Use picked face fill that tag. For card 1's top face that is `z1`, not `stack.top.top`.
  - The results then read *Heat rate through z0* beside *Heat rate through z1*.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D가 고른 면의 경계 이름을 모델 자신의 방식으로 채웁니다(실험적).**
  - 모델이 이미 영역 옆면 태그(카드 1의 `z0`)로 경계를 부르고, 고른 면이 다른 면에 없는 태그를 지니면 Use for → Fixed temperature와 Use picked face는 그 태그를 채웁니다. 카드 1의 윗면은 `stack.top.top`이 아니라 `z1`입니다.
  - 그러면 결과는 *Heat rate through z0* 옆에 *Heat rate through z1*로 읽힙니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
