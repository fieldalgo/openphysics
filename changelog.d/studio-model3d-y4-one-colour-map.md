# Changed

## English

- `simcase`: **Studio 3D colours the surface and the cut with one map (experimental).**
  - The surface now uses the cut's saturated map: blue through cyan, green, amber and orange to red. Before, the surface was blue–white–red and the cut a rainbow.
  - Each keeps its own range.
  - A line under the cut legend gives the cut's span, for example *Cut z = 505 µm spans 8.43044 K; the colours stretch that range, so mesh-scale steps show.*
  - The ripple around a via on a cut is the P1 field's mesh-scale variation, not a drawing defect: it falls from 0.30 K to 0.10 K (rms) when the element size halves.

  [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase`: **Studio 3D가 면과 단면을 한 지도로 칠합니다(실험적).**
  - 면은 이제 단면의 채도 높은 지도를 씁니다: 파랑에서 청록, 초록, 호박색, 주황을 거쳐 빨강까지. 이전에는 면이 파랑–흰색–빨강, 단면이 무지개였습니다.
  - 각자 제 범위를 유지합니다.
  - 단면 범례 아래 한 줄이 단면의 폭을 밝힙니다. 예: *Cut z = 505 µm spans 8.43044 K; the colours stretch that range, so mesh-scale steps show.*
  - 단면에서 비아 둘레의 잔물결은 그리기 결함이 아니라 P1 장의 메시 크기 변동입니다: 요소 크기를 반으로 하면 0.30 K에서 0.10 K(rms)로 줄어듭니다.

  [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
