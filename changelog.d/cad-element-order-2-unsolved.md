# Changed

## English

- `simcase` Studio: **a CAD structural study at `element_order` 2 whose iteration is not accepted is refused with its own reason.** Above 76,000 unknowns the order 2 solve only iterates (CAD document version 16 section 15.4). When galerkin does not accept the iteration, the run now answers `CAD_STRUCTURE` `unsolved` with `{unknowns, factored_limit, element_order}`. The message says to use a larger mesh size or element order 1. Before, it answered the generic "elastic solve failed" sentence. Bending-dominated models are where this happens: three cantilevers of 87,138 to 514,227 unknowns in the order 2 calibration.

## 한국어

- `simcase` Studio: **`element_order` 2 CAD 구조 해석의 반복이 받아들여지지 않으면 자체 사유로 거부합니다.** order 2 풀이는 미지수 76,000을 넘으면 반복만 씁니다(CAD 문서 버전 16 15.4절). galerkin이 그 반복을 받아들이지 않으면 이제 `CAD_STRUCTURE` `unsolved`와 `{unknowns, factored_limit, element_order}`로 답합니다. 메시지는 더 큰 메시 크기나 요소 차수 1을 쓰라고 안내합니다. 전에는 일반적인 "elastic solve failed" 문장으로 답했습니다. 굽힘이 지배하는 모델에서 생깁니다. order 2 보정에서는 미지수 87,138~514,227인 외팔보 셋이 그랬습니다.
