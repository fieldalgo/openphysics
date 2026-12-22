# Changed

## English

- `meshloom`: **the floor repair no longer repeats a search whose answer cannot have changed.** Its compass search of a vertex depends on that vertex's star alone, but it was run again for every low tetrahedron sharing the vertex. Where a fine surface faces a coarse interior, thousands of them share one vertex with a star of thousands. In a hollow sphere of radii 10 and 5 mm at a curve tolerance of 0.02 mm, the repair took 50 of 54 s. A vertex whose search moved nothing is now left alone until a vertex of its star moves. That sphere takes 5.7 s and, at 0.01 mm, 12.5 s instead of 161 s. Parts where the repair was already short take the same time. Meshes are byte-identical. `stats` counts the searches (`floor_searches`).

## 한국어

- `meshloom`: **하한 보수가 답이 달라질 수 없는 탐색을 되풀이하지 않습니다.** 꼭짓점의 나침반 탐색은 그 꼭짓점의 별에만 달려 있는데, 그 꼭짓점을 공유하는 하한 아래 사면체마다 다시 돌았습니다. 촘촘한 표면이 성긴 내부를 마주하는 곳에서는 이런 사면체 수천 개가 별이 수천 개인 꼭짓점 하나를 공유합니다. 반지름 10 mm와 5 mm의 속 빈 구를 곡선 허용오차 0.02 mm로 메시할 때 54 s 중 50 s가 이 보수였습니다. 이제 아무것도 옮기지 못한 꼭짓점은 그 별의 꼭짓점이 움직일 때까지 다시 탐색하지 않습니다. 이 구는 5.7 s, 0.01 mm에서는 161 s 대신 12.5 s가 걸립니다. 보수가 원래 짧던 부품은 걸리는 시간이 같습니다. 메시는 바이트까지 같습니다. `stats`가 탐색을 셉니다(`floor_searches`).
