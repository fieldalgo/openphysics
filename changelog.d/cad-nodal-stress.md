# Added

## English

- Studio CAD, server side: **a second-order study with curved edges records each body's largest von Mises stress read at the nodes**, and where it is (`max_von_mises_nodal_pa`, `max_von_mises_nodal_at_mm`), beside the largest mean of a tetrahedron. With 12 pieces to a circle it is 0.2 % high at a hole and 2.0 % low at a fillet, where the tetrahedron mean is 9 and 17 % low. At sharp inner corners it grows without limit as the mesh is refined. Records with straight edges are unchanged. [Workspace guide](docs/packages/simcase/workspace.md)
- The workspace guide says when second-order elements with curved edges are worth using, with measured values, and when not: a flat chip package gains nothing.

## 한국어

- Studio CAD 서버: **곡선 2차 요소로 푼 스터디의 기록에 바디마다 절점에서 읽은 최대 폰 미제스 응력과 그 위치를 남깁니다**(`max_von_mises_nodal_pa`, `max_von_mises_nodal_at_mm`). 사면체 평균의 최댓값 옆에 놓입니다. 원을 12조각으로 나누면 구멍에서 0.2 % 크고 필렛에서 2.0 % 작습니다. 사면체 평균은 같은 곳에서 9 %, 17 % 작습니다. 날카로운 안쪽 모서리에서는 메시를 줄일수록 한없이 커집니다. 곧은 변의 기록은 그대로입니다. [작업 공간 안내](packages/simcase/workspace.md)
- 작업 공간 안내에 곡선 2차 요소를 쓰면 좋은 때와 이득이 없는 때를 잰 값과 함께 적었습니다. 평평한 칩 패키지에서는 이득이 없습니다.
