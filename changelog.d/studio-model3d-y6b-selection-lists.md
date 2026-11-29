# Added

## English

- `simcase`: **Studio 3D: selection lists from picked faces (experimental).**
  - A Fixed temperature page, and a boundary selection's page, list the feature's faces, with **Remove** and **Add picked face**. A face already in the feature is refused (*Face 5 is already in Fixed temperature 1.*). An inner face is refused in the heat kind's words, with the document unchanged.
  - On the meshloom route a feature of several faces is one `{"boundary": {"any": [...]}}` selection with one key on it. On the builder and extrude routes, which take no selections, it is one key per face with the same value, shown as one tree row (*Fixed temperature 1 · 3 faces · 300 K*).
  - Limitation: on those two routes, keys with equal values show as one feature.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D: 고른 면으로 만드는 선택 목록(실험적).**
  - Fixed temperature 페이지와 경계 선택의 페이지는 특징의 면을 **Remove**, **Add picked face**와 함께 나열합니다. 이미 특징에 든 면은 거부됩니다(*Face 5 is already in Fixed temperature 1.*). 안쪽 면은 열 종류의 말로 거부되고 문서는 바뀌지 않습니다.
  - meshloom 경로에서 여러 면의 특징은 `{"boundary": {"any": [...]}}` 선택 하나와 그 위의 키 하나입니다. 선택을 받지 않는 builder와 extrude 경로에서는 면마다 같은 값의 키 하나이고, 트리 행 하나로 보입니다(*Fixed temperature 1 · 3 faces · 300 K*).
  - 한계: 그 두 경로에서는 값이 같은 키들이 한 특징으로 보입니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
