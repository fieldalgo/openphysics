# Fixed

## English

- meshloom: **a facet point on an edge up to its rounding no longer splits one side of that edge alone.** The circumcentre of a right triangle lies on its hypotenuse; rounded to the far side, and with the Delaunay cavity not insertable, the minimal cavity split only the far triangle and left a subfacet whose area was a rounding error, so its next split ended in "subfacet … is degenerate in doubles" (E2E inputs from the boundary-recovery readiness generator, among them its mixed 1e4 surface). Such a point is now not inserted and the subfacet is counted in `stats["exempt_subfacets"]`. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **반올림 범위에서 변 위에 있는 facet 점이 더는 그 변의 한쪽만 나누지 않습니다.** 직각 삼각형의 외심은 빗변 위에 있습니다. 반올림으로 건너편에 놓이고 Delaunay 공동을 넣을 수 없으면, 최소 공동이 건너편 삼각형만 나눠 넓이가 반올림 오차인 subfacet을 남겼습니다. 그래서 다음 분할이 "subfacet … is degenerate in doubles"로 끝났습니다(경계 복원 준비 생성기의 E2E 입력, 그중 mixed 1e4 표면). 이제 그런 점은 넣지 않고 그 subfacet을 `stats["exempt_subfacets"]`에 셉니다. [meshloom](packages/meshloom/overview.md).
