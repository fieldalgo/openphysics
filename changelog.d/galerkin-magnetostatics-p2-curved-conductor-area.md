# Fixed

## English

- `galerkin`: a P2 magnetostatic conductor whose triangles have curved (`curved_edges`) edges now carries exactly its current: its uniform density is the current over the curved area, where the polygonal area made the current too large by their ratio (0.65 % on a coax with 32 segments). Results without a curved conductor triangle are unchanged bit for bit. [2D magnetostatics](docs/packages/galerkin/magnetostatics.md#quadratic-p2-elements).

## 한국어

- `galerkin`: 곡선(`curved_edges`) 변을 가진 삼각형 위의 P2 정자기 도체가 이제 정확히 지정 전류를 나릅니다. 균일 밀도를 곡선 넓이로 나눠 계산합니다. 전에는 다각형 넓이를 써서 전류가 넓이 비만큼 컸습니다(32분할 동축에서 0.65 %). 곡선 도체 삼각형이 없는 결과는 비트 단위로 그대로입니다. [2D 정자기](packages/galerkin/magnetostatics.md#2차p2-요소).
