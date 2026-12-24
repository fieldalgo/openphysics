# Fixed

## English

- `simcase`: **a side that a selection holds is no longer reported as free.** `I-DEFAULT-BOUNDARY` compared names, so a document that gave a temperature, potential, displacement, velocity or load to a selection equal to the left side was told that the left side has no condition. The 2D heat, electric, Joule, mechanics, electrostatic, magnetostatic, flow and species documents, and the 3D heat and Joule ones, now compare the curves or faces. A side held in part is reported as "a part of" it. [Document format](docs/packages/simcase/document_format.md).
- `simcase`: **`thermal.conjugate2d` and `thermal.buoyant2d` accept the inlet's temperature under a selection.** They were refused with "fluid enters through 'left'" although the selection held the left side. [Conjugate heat transfer](docs/packages/simcase/conjugate_heat.md).

## 한국어

- `simcase`: **선택이 잡은 옆면을 조건이 없다고 알리지 않습니다.** `I-DEFAULT-BOUNDARY`가 이름만 비교해서, 왼쪽 옆면과 같은 선택에 온도, 전위, 변위, 속도, 하중을 준 문서에도 왼쪽 옆면에 조건이 없다고 했습니다. 2D 열·전기·Joule·역학·정전기·정자기·유동·화학종 문서와 3D 열·Joule 문서는 이제 곡선이나 면을 비교합니다. 일부만 잡힌 옆면은 그 일부("a part of")라고 알립니다. [문서 형식](packages/simcase/document_format.md).
- `simcase`: **`thermal.conjugate2d`와 `thermal.buoyant2d`가 선택으로 준 입구 온도를 받아들입니다.** 선택이 왼쪽 옆면을 잡고 있어도 "fluid enters through 'left'"라며 거부했습니다. [복합 열전달](packages/simcase/conjugate_heat.md).
