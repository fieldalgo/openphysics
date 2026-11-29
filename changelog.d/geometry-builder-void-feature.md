# Fixed

## English

- A void cylinder through the whole domain or a void sphere in a box is meshed as a hole through the general route. Before, the builder route took them: a lone void sphere raised `KeyError: None` (Studio's check answered HTTP 500), and a full-height void via, such as card 2 with its via's material null, raised `KeyError: 'via_side'` while meshing after an estimate that counted the void. [3D through meshloom](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- 도메인 높이 전체를 지나는 빈 원통이나 상자 안의 빈 구를 일반 경로로 구멍으로 메시합니다. 전에는 builder 경로가 받아서, 홀로 있는 빈 구는 `KeyError: None`을 냈고(Studio 확인은 HTTP 500으로 답함), 높이 전체를 지나는 빈 비아(비아 재료를 null로 둔 카드 2 등)는 빈 곳까지 센 추정 뒤에 메시하다가 `KeyError: 'via_side'`를 냈습니다. [meshloom을 거치는 3D](packages/simcase/geometry_engine3d.md#사용).
