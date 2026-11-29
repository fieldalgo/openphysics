# Changed

## English

- `simcase`: **Studio 3D words every estimated mesh time the same way, as an upper bound (experimental).**
  - Messages, Mesh 1 and the header now give one wording for the same size, for example *up to about 45 s*. Before, they could disagree (*about 45 s* and *about 40 s*).
  - The estimate runs about 3–4× above the measured time, hence *up to*.
  - While the mesh is refused, the header reads *Mesh is not available: see Messages.*, not an earlier *Ready* or *Meshing* line.
  - The Mesh and Run buttons keep their place when the message beside them changes.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D가 모든 메시 추정 시간을 같은 말, 상한으로 씁니다(실험적).**
  - Messages, Mesh 1, 머리글은 이제 같은 크기에 한 표현을 씁니다. 예: *up to about 45 s*. 이전에는 서로 달랐습니다(*about 45 s*와 *about 40 s*).
  - 추정이 잰 시간보다 3–4배쯤 높으므로 *up to*입니다.
  - 메시가 거부된 동안 머리글은 이전 *Ready*나 *Meshing* 줄이 아니라 *Mesh is not available: see Messages.*로 읽힙니다.
  - 옆의 메시지가 바뀌어도 Mesh와 Run 버튼은 제자리에 있습니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
