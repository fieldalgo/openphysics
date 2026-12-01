# Fixed

## English

- `simcase` Studio: **the 3D check's "covered by" counts only volume shared inside the domain.** A later feature that overlapped a feature only outside the domain was listed in its `covered_by` while the entry said `full` (a box reaching to x = -5 and an L-shaped extrude whose arm overlaps it at x < 0: `[1]`, now `[]`). A later feature is still listed when an even later one hides the volume they share, as for boxes before. [3D view, what it sends and answers](docs/packages/simcase/studio_3d.md#what-it-sends-and-answers).

## 한국어

- `simcase` Studio: **3D 검사의 "covered by"는 영역 안에서 함께 차지하는 부피만 셉니다.** 영역 밖에서만 겹치는 뒤쪽 기능도 `covered_by`에 나열되면서 항목은 `full`이라고 했습니다(x = -5까지 닿는 상자와 x < 0에서 그 상자와 겹치는 팔을 가진 L자 extrude: `[1]`, 이제 `[]`). 함께 차지하는 부피를 더 뒤쪽 기능이 가리면 그 뒤쪽 기능은 이전 상자에서처럼 여전히 나열됩니다. [3D 보기, 보내는 것과 응답](packages/simcase/studio_3d.md#보내는-것과-응답).
