# Fixed

## English

- `meshloom`: **a new point is no longer placed almost on top of an existing one inside a body.** One such point, 0.006 mm from another in a mesh of 47 mm elements, grew 823 tiny tetrahedra around it, and Studio refused the mesh with "fails its sliver check". Refinement now leaves a tetrahedron whose circumcentre lies within 1/128 of its circumradius of a vertex.

## 한국어

- `meshloom`: **물체 안에서 새 점을 이미 있는 점에 거의 겹쳐 놓지 않습니다.** 요소 크기가 47 mm인 메시에서 다른 점과 0.006 mm 떨어진 점 하나가 둘레에 아주 작은 사면체 823개를 만들었고, Studio가 "fails its sliver check"라며 메시를 거부했습니다. 이제 외접구 중심이 꼭짓점에서 외접구 반지름의 1/128 안에 있으면 그 사면체를 그대로 둡니다.
