# Fixed

## English

- `simcase`: **a 3D component of one `layers` feature now has the height of its domain (wrong answers before).** Its layers were meshed alone: a domain that ended inside them did not cut them, and a background with a material above or below them was left out, without a word. A 10 mm layer in a 5 mm domain gave half the heat it should. Every 3D kind that meshes such a component was affected. The layers are now clipped to the domain, and the background fills the rest as the region `background`. A document whose layers end on the domain gives the same mesh and the same answer as before, bit for bit. `simcase.stack.read_stack` clips the same way and refuses a stack beside a filled background. A layer that the domain cuts or leaves out is reported (`I-LAYER-CLIPPED`, info), and a layer named `background` is refused where the background fills the rest. [Mesh routes](docs/packages/simcase/thermal_steady3d.md#mesh-routes).

## 한국어

- `simcase`: **`layers` 피처 하나뿐인 3D 구성 요소가 이제 도메인의 높이를 가집니다(전에는 틀린 답).** 층만 메시했습니다. 층 안에서 끝나는 도메인이 층을 자르지 않았고, 층의 위나 아래에 있는 재료 배경도 빠졌는데 아무 말도 없었습니다. 5 mm 도메인의 10 mm 층은 열량이 절반이었습니다. 이런 구성 요소를 메시하는 모든 3D 종류가 그랬습니다. 이제 층을 도메인으로 자르고, 나머지는 배경이 영역 `background`로 채웁니다. 층이 도메인의 면에서 끝나는 문서는 메시와 답이 전과 비트까지 같습니다. `simcase.stack.read_stack`도 같은 방식으로 자르고, 배경이 채운 높이가 있으면 거부합니다. 도메인이 자르거나 뺀 층은 알리고(`I-LAYER-CLIPPED`, 정보), 배경이 나머지를 채울 때 이름이 `background`인 층은 거부합니다. [메시 경로](packages/simcase/thermal_steady3d.md#메시-경로).
