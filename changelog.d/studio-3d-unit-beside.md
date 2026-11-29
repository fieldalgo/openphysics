# Fixed

## English

- Studio: **a 3D length box shows the component's unit beside it only where that unit applies**, an empty box or a bare number. Mesh 1's *Element size* read *40 um µm*, and *0.02 mm µm* after typing *0.02 mm*. A quantity, a parameter or an expression now shows no unit beside it. A bare number in a feature's optional *Element size* is stored with the component's unit (*5* becomes *5 um*), as Mesh 1's is. Before, it was stored as the number 5, which the server refused for the whole model (*E-UNIT-MISSING*). Each input keeps its label as its name and is now described (`aria-describedby`) by the unit beside it, the note under it and a draft's problem. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- Studio: **3D 길이 칸이 구성 요소의 단위를 그 단위가 맞는 곳에서만, 즉 빈 칸이나 단위 없는 수 옆에만 보입니다.** Mesh 1의 *Element size*가 *40 um µm*로, *0.02 mm*를 넣은 뒤에는 *0.02 mm µm*로 읽혔습니다. 이제 물리량, 매개변수, 식 옆에는 단위가 없습니다. 피처의 선택적 *Element size*에 넣은 단위 없는 수는 Mesh 1처럼 구성 요소의 단위와 함께 저장됩니다(*5*는 *5 um*). 이전에는 수 5로 저장되었고 서버가 모델 전체를 거부했습니다(*E-UNIT-MISSING*). 입력은 라벨을 이름으로 그대로 두고, 이제 옆의 단위, 아래의 메모, 초안의 문제가 입력을 설명합니다(`aria-describedby`). [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
