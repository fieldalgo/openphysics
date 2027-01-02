# Fixed

## English

- Studio's 2D conjugate heat page refuses to blank the dynamic viscosity of the only fluid the regions use, naming the material: `thermal.conjugate2d` needs a fluid region. With another fluid left the material still becomes a solid. Before, the edit left a document the reader refused, and the 2D page has no Undo.
- Studio's 2D conjugate heat page refuses to change the heat condition of the only boundary with a prescribed temperature or a positive convection (the chip channel's inlet) to one that anchors nothing, and says why: a steady document needs one somewhere, and where fluid enters, that inlet needs its temperature. With another anchor left the edit is made. Before, the page left a document the reader refused as pure Neumann.
- Studio's 2D semiconductor page refuses to tick a recombination mechanism whose values a semiconductor material does not give (Auger on the shipped pn diode and MOS capacitor, whose silicon gives no Auger coefficients), naming the material and the missing keys to add in the document. Before, the page left a document the reader refused, and the material form could not add the keys.
- Studio's 2D semiconductor page can switch SRH (or Auger) off again: unticking a mechanism removes from each semiconductor material the values only it reads (SRH's electron and hole lifetimes), and the status line lists each removed key with its value, as the 2D page has no Undo. Before, the lifetimes stayed and the reader refused them (E-UNREAD "recombination does not list 'srh'").
- Studio's 2D flow page writes the left side of an axisymmetric component that starts at r = 0 (the shipped pipe) as the symmetry axis, with no condition, and refuses a velocity or traction on it, naming the axis. Before, the row offered it as a boundary and the edit left a document the reader refused (E-SELECTION-UNKNOWN "'left' is not a boundary name of the component").

## 한국어

- Studio의 2D 공액 열전달 화면은 영역이 쓰는 유일한 유체의 점성 계수를 비우는 편집을 재료 이름을 들어 거부합니다. `thermal.conjugate2d`에는 유체 영역이 필요합니다. 다른 유체가 남아 있으면 재료는 전처럼 고체가 됩니다. 전에는 이 편집이 읽기 도구가 거부하는 문서를 남겼고, 2D 화면에는 실행 취소가 없습니다.
- Studio의 2D 공액 열전달 화면은 지정 온도나 양의 대류가 있는 유일한 경계(칩 채널의 입구)의 열 조건을 아무것도 고정하지 않는 조건으로 바꾸는 편집을 거부하고 까닭을 말합니다. 정상 문서에는 어딘가에 그것이 하나 있어야 하고, 유체가 들어오는 곳에서는 그 입구의 온도가 필요합니다. 다른 고정 경계가 남아 있으면 편집은 그대로 됩니다. 전에는 읽기 도구가 순수 노이만 문제로 거부하는 문서가 남았습니다.
- Studio의 2D 반도체 화면은 반도체 재료가 값을 주지 않는 재결합 메커니즘(배포한 pn 다이오드와 MOS 커패시터에서는 실리콘에 오제 계수가 없어 오제)을 켜는 편집을 거부하고, 재료와 문서에 넣을 빠진 키를 말합니다. 전에는 읽기 도구가 거부하는 문서가 남았고, 재료 양식으로는 그 키를 넣을 수 없었습니다.
- Studio의 2D 반도체 화면에서 SRH(또는 오제)를 다시 끌 수 있습니다. 메커니즘을 끄면 그 메커니즘만 읽는 값(SRH의 전자·정공 수명)을 반도체 재료마다 지우고, 2D 화면에는 실행 취소가 없으므로 상태 줄이 지운 키를 그 값과 함께 적습니다. 전에는 수명이 남아 읽기 도구가 거부했습니다(E-UNREAD "recombination does not list 'srh'").
- Studio의 2D 유동 화면은 r = 0에서 시작하는 축대칭 성분(배포한 관)의 왼쪽 변을 조건 없는 대칭축으로 적고, 그 위의 속도나 견인력을 축을 들어 거부합니다. 전에는 행이 그것을 경계로 내놓았고, 그 편집이 읽기 도구가 거부하는 문서를 남겼습니다(E-SELECTION-UNKNOWN "'left' is not a boundary name of the component").
