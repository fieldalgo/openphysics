# Changed

## English

- meshloom: **after cap removal, slivers whose vertices all lie on the boundary or an interface are offered to the cap step's edge-ring star, longest edge first (experiment).** `stats` adds `bcap_targets` and `bcap_removals`. On most such slivers the one-point star is worse or invalid, or the edge is a subsegment, so few are removed.

## 한국어

- meshloom: **덮개 제거 뒤, 꼭짓점이 모두 경계나 경계면 위에 있는 sliver를 긴 변부터 덮개 단계의 변 고리 별 치환에 넘깁니다(실험).** `stats`에 `bcap_targets`와 `bcap_removals`가 더해집니다. 이런 sliver 대부분에서 한 점 별은 더 나쁘거나 유효하지 않고, 아니면 그 변이 subsegment라서 지워지는 것은 적습니다.
