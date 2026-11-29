# Fixed

## English

- Studio: each field of a 3D feature, Mesh 1 and Heat transfer (3D) is named by its label alone (*cx*, *layer 1 thickness*, *Element size*), so a screen reader or `getByLabel('cx')` finds its input; the name also held the SI note and any Restore button, so it matched nothing. A length box that is empty or holds a bare number shows the component's unit beside it. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- Studio: 3D 특징, Mesh 1, Heat transfer (3D)의 칸마다 이름이 라벨 하나뿐이라(*cx*, *layer 1 thickness*, *Element size*) 화면 읽기 프로그램이나 `getByLabel('cx')`가 입력을 찾습니다. 이전에는 이름에 SI 메모와 Restore 버튼까지 들어가 아무것과도 맞지 않았습니다. 비어 있거나 단위 없는 수를 담은 길이 칸은 옆에 구성 요소의 단위를 보입니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
