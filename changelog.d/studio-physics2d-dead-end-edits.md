# Fixed

## English

- Studio's 2D conjugate heat page refuses to blank the dynamic viscosity of the only fluid the regions use, naming the material: `thermal.conjugate2d` needs a fluid region. With another fluid left the material still becomes a solid. Before, the edit left a document the reader refused, and the 2D page has no Undo.
- Studio's 2D conjugate heat page refuses to change the heat condition of the only boundary with a prescribed temperature or a positive convection (the chip channel's inlet) to one that anchors nothing, and says why: a steady document needs one somewhere, and where fluid enters, that inlet needs its temperature. With another anchor left the edit is made. Before, the page left a document the reader refused as pure Neumann.

## 한국어

- Studio의 2D 공액 열전달 화면은 영역이 쓰는 유일한 유체의 점성 계수를 비우는 편집을 재료 이름을 들어 거부합니다. `thermal.conjugate2d`에는 유체 영역이 필요합니다. 다른 유체가 남아 있으면 재료는 전처럼 고체가 됩니다. 전에는 이 편집이 읽기 도구가 거부하는 문서를 남겼고, 2D 화면에는 실행 취소가 없습니다.
- Studio의 2D 공액 열전달 화면은 지정 온도나 양의 대류가 있는 유일한 경계(칩 채널의 입구)의 열 조건을 아무것도 고정하지 않는 조건으로 바꾸는 편집을 거부하고 까닭을 말합니다. 정상 문서에는 어딘가에 그것이 하나 있어야 하고, 유체가 들어오는 곳에서는 그 입구의 온도가 필요합니다. 다른 고정 경계가 남아 있으면 편집은 그대로 됩니다. 전에는 읽기 도구가 순수 노이만 문제로 거부하는 문서가 남았습니다.
