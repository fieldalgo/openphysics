# Fixed

## English

- meshloom: **refinement that splits towards a very small input angle until points meet in doubles now names the corner.** At a corner where input segments meet at well under a degree (a readiness terrain's wall at 0.57 and 0.67 degrees), the concentric shells halved towards the apex until refinement failed with a bare "subfacet … is degenerate in doubles". The `RefineError` now names the input vertex and the smallest angle between its segments, and says to widen the angles or join the segments in one facet. Inputs that mesh are unchanged. [meshloom limits](docs/packages/meshloom/overview.md#limits).

## 한국어

- meshloom: **아주 작은 입력 각을 향해 점들이 doubles에서 만날 때까지 나누던 세분화가 이제 그 모서리를 댑니다.** 입력 선분이 1° 훨씬 아래로 만나는 모서리(readiness terrain 벽의 0.57°, 0.67°)에서 동심 껍질이 꼭짓점 쪽으로 반씩 내려가다가, 세분화가 이름 없는 "subfacet … is degenerate in doubles"로 실패했습니다. 이제 `RefineError`가 그 입력 꼭짓점과 그 선분들 사이의 가장 작은 각을 대고, 각을 넓히거나 선분을 한 facet에 넣으라고 알려 줍니다. 메시되던 입력은 그대로입니다. [meshloom 한계](packages/meshloom/overview.md#한계).
