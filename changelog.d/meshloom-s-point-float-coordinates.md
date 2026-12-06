# Changed

## English

- meshloom: **each segment point's float-filter coordinates are computed once, when the point is added,** next to its interval cache, instead of on every predicate call. The values are those the predicates computed before, so every sign is the same.

## 한국어

- meshloom: **선분 위 점의 float 필터 좌표를 점을 넣을 때 한 번 계산해** 구간 캐시 옆에 둡니다. 그동안은 판정을 부를 때마다 다시 계산했습니다. 값이 전과 같으므로 모든 부호가 같습니다.
