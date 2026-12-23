# Fixed

## English

- `gmshio`: **`generate` names a `.geo` file that does not exist** (`FileNotFoundError`). Gmsh wrote an empty mesh for it, and the reader failed with `KeyError: 'Nodes'`.

## 한국어

- `gmshio`: **`generate`가 없는 `.geo` 파일의 이름을 알려 줍니다**(`FileNotFoundError`). 전에는 Gmsh가 빈 메시를 쓰고, 읽을 때 `KeyError: 'Nodes'`가 났습니다.
