# Added

## English

- `simcase` Studio: **the 3D builder takes Extrude features.** Geometry 1 › Add feature offers **Extrude** beside Box, Layers, Cylinder and Sphere (it was greyed). An extrude's form has a profile chooser (Rectangle, Trapezoid, Polygon), the profile's fields (a rectangle's x, y, w, h; a trapezoid's cx, y, w, w_top, h; a polygon's vertex table of 3 to 12 rows with Add vertex and Remove vertex), zmin and zmax, the material and an element size. Every field is a length as in the other forms (a number, a quantity, a parameter or an expression). Studio guards only sizes above 0, zmin < zmax and, for a polygon written in numbers, edges that cross or touch; the server's check decides the rest in the engine's words, and the tree marks the feature a refusal names. The model is drawn, picked, cut, meshed, run, undone and saved as the other features are. A sloped side reads *Face N · sloped* in the names panel, and the hint of an interior sloped face says *the region on one side of it* (it read *+null side*). [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase` Studio: **3D 빌더가 Extrude 피처를 받습니다.** Geometry 1 › Add feature가 Box, Layers, Cylinder, Sphere 옆에 **Extrude**를 내놓습니다(전에는 흐리게 보였습니다). 압출 양식에는 단면 선택(Rectangle, Trapezoid, Polygon), 단면의 필드(사각형의 x, y, w, h, 사다리꼴의 cx, y, w, w_top, h, 다각형의 3–12행 꼭짓점 표와 Add vertex, Remove vertex), zmin과 zmax, 재료, 요소 크기가 있습니다. 모든 필드는 다른 양식과 같은 길이입니다(숫자, 양, 매개변수, 식). Studio는 0보다 큰 크기, zmin < zmax, 그리고 숫자로 쓴 다각형에서 교차하거나 닿는 변만 확인합니다. 나머지는 서버의 확인이 엔진의 말로 정하고, 트리는 거부가 가리키는 피처를 표시합니다. 모델은 다른 피처처럼 그리고, 고르고, 자르고, 메시하고, 실행하고, 되돌리고, 저장합니다. 기운 옆면은 이름 패널에서 *Face N · sloped*로 읽히고, 안쪽에 있는 기운 면의 안내는 *the region on one side of it*이라고 합니다(전에는 *+null side*). [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
