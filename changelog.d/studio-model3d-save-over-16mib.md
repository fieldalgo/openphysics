# Changed

## English

- `simcase`: **Studio saves a 3D model over 16 MiB, keeping the maps that fit, instead of refusing it.** Ten runs of card 1 at 6.4 µm are 17.7 MB: a run is 1.77 MB with its surface map and 2.5 KB without it. Save and the session export now ask *Session is 18 MB; the limit is 16 MiB. Keep the maps of the run shown and of the newest runs that fit? …*, with **Keep the maps that fit**. Keep keeps the run shown in Results first, then the newest, and from the first map that does not fit writes every later run without its map, in the values-only form `thermal-steady3d-run-v1` already has. The notice names those runs. Under the limit nothing changes, byte for byte, and no file format changes. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio가 16 MiB를 넘는 3D 모델을 거부하지 않고 들어가는 맵만 남겨 저장합니다.** 카드 1을 6.4 µm로 돌린 실행 열 개는 17.7 MB이고, 실행 하나는 표면 맵과 함께 1.77 MB, 맵 없이 2.5 KB입니다. 이제 Save와 세션 내보내기가 *Session is 18 MB; the limit is 16 MiB. Keep the maps of the run shown and of the newest runs that fit? …*라고 묻고 **Keep the maps that fit**을 둡니다. Keep은 Results에 보이는 실행을 먼저, 그다음 최신 실행을 남기며, 들어가지 않는 첫 맵부터는 이후 실행을 모두 `thermal-steady3d-run-v1`에 이미 있는 값만 형식으로 맵 없이 씁니다. 알림이 그 실행들을 밝힙니다. 한도 안에서는 바이트까지 그대로이며 파일 형식은 바뀌지 않습니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
