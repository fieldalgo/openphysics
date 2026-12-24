# Fixed

## English

- CAD meshing: **a tilted planar face whose samples end not exactly in one plane is given as locked triangles of its own samples instead of being refused.** A planar face not normal to an axis stays one facet while its samples are exactly coplanar on the doubles. When planes normal to an axis beside it put their shared samples on their own coordinate at the end, those samples could move off the tilted plane by rounding. The face was then refused `surface` (the public NIST CTC-01 rd, face 398, at h 7 and 5.5 mm). Such a face is now joined into triangles in its plane, no point added, as a plane on its lattice is, and listed in the PLC's `curved` entries as a plane sampled into triangles is (surface `plane`, sampling `projection`, `deviation_mm` the largest distance of its vertices from the exact plane), so the mesh's volume and depth checks read it the same way. Every face that stays exactly coplanar is given as before.

## 한국어

- CAD 메시: **표본이 끝에 정확히 한 평면에 놓이지 않는 기운 평면 면을 거부하지 않고, 그 면 자신의 표본으로 만든 잠긴 삼각형으로 줍니다.** 축에 수직이 아닌 평면 면은 표본이 배정밀도에서 정확히 한 평면에 있는 동안 한 면(facet)으로 남습니다. 옆의 축에 수직인 평면들이 끝에 공유 표본을 자기 좌표로 옮기면서, 그 표본이 반올림만큼 기운 평면을 벗어날 수 있었습니다. 그러면 그 면이 `surface`로 거부되었습니다(공개 NIST CTC-01 rd 면 398, h 7과 5.5 mm). 이제 그런 면을 점을 더하지 않고 그 평면에서 삼각형으로 이어, 격자에 놓인 평면처럼 주고, 삼각형으로 표본한 평면처럼 PLC의 `curved` 항목에 올립니다(surface `plane`, sampling `projection`, `deviation_mm`은 꼭짓점이 정확한 평면에서 벗어난 가장 큰 거리). 그래서 메시의 부피·깊이 검사가 그 면을 같은 방식으로 읽습니다. 정확히 한 평면에 남는 면은 모두 전과 같이 줍니다.
