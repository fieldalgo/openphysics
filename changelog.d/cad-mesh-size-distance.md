# Fixed

## English

- Studio CAD: **a size given to faces no longer holds a run back for minutes before meshing.** The expected element count and the mesher's size field measured the distance from every point to every triangle of those faces; on a part with 10 small fillets sized this took about 18 minutes, without a limit, and the mesher then ran out of its 180 s. A tree now picks the triangles that can be the nearest and only those are measured, by the same arithmetic: every distance, count and mesh is the same double as before. On that part the count takes 6 s and the mesh 18 s; on two others with 14 and 24 sized fillets the count takes 22 s and 24 s.

## 한국어

- Studio CAD: **면에 크기를 주었을 때 메시를 만들기 전에 몇 분씩 기다리던 일이 없어졌습니다.** 예상 요소 수와 메시 생성기의 크기 함수가 점마다 그 면의 모든 삼각형까지 거리를 쟀습니다. 작은 필렛 10개에 크기를 준 부품에서 이 일이 제한 없이 약 18분 걸렸고, 메시 생성기도 180초 한도를 넘겼습니다. 이제 트리가 가장 가까울 수 있는 삼각형만 고르고, 그 삼각형만 같은 산술로 잽니다. 거리, 요소 수, 메시는 모두 전과 같은 배정밀도 값입니다. 그 부품에서 요소 수 계산은 6초, 메시는 18초가 걸리고, 크기를 준 필렛이 14개와 24개인 다른 두 부품에서는 요소 수 계산이 22초와 24초입니다.
