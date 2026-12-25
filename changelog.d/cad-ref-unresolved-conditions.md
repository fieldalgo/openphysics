# Changed

## English

- CAD: **a refusal for faces of conditions that no longer exist names them all.** When a change to the model (a larger clean-up size, an edited feature) removes faces that conditions use, the refusal `CAD_REF_UNRESOLVED` now gives `params.conditions`: every condition with such a face, in document order, and those faces. Before, the first one stopped the run and no face was named. The faces are found from the model's face table before any sampling, so the refusal comes as quickly as before.

## 한국어

- CAD: **더는 없는 조건의 면에 대한 거부가 그 면을 모두 이름 댑니다.** 모델을 바꾸어(더 큰 정리 크기, 고친 형상) 조건이 쓰는 면이 없어지면, 거부 `CAD_REF_UNRESOLVED`가 이제 `params.conditions`를 줍니다. 그런 면이 있는 조건마다 문서 순서로 그 면들을 담습니다. 전에는 처음 하나에서 멈추고 아무 면도 이름 대지 않았습니다. 면은 표본하기 전에 모델의 면 표에서 찾으므로 거부는 전처럼 빨리 옵니다.
