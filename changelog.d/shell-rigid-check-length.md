# Fixed

## English

- `galerkin`, `simcase`: **shells that are supported well enough are no longer refused because of their size or place.** `solve_shell` and `solve_laminated_shell` said "supports leave a rigid motion of the shell free" for a shell of about 1 nm or less held at points, and for shells far from the origin: held at an edge, 1 m in size and 1,000 km away. The check now looks at each part from its own middle and in units of its size. Answers do not change.

## 한국어

- `galerkin`, `simcase`: **충분히 지지한 쉘을 크기나 놓인 자리 때문에 거부하지 않습니다.** `solve_shell`과 `solve_laminated_shell`은 점으로 지지한 1 nm쯤 이하의 쉘과 원점에서 먼 쉘(변을 고정한 1 m 쉘이 1,000 km 떨어진 경우)에 "supports leave a rigid motion of the shell free"라고 했습니다. 이제 이어진 부분마다 그 가운데에서, 그 크기를 단위로 검사합니다. 답은 바뀌지 않습니다.
