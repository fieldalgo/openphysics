# Changed

## English

- `galerkin`: **a laminate with a temperature needs every ply's `linear_expansion_coefficient`.** A missing one counted as 0, with a warning in the failure functions and without a word in `solve_laminated_plate` and `solve_laminated_shell`. Both now refuse it; give 0 for a ply that does not expand. [Laminated plates](docs/packages/galerkin/laminated_plate.md).

## 한국어

- `galerkin`: **온도를 받는 적층에는 모든 층의 `linear_expansion_coefficient`가 있어야 합니다.** 없는 값은 0으로 쳤고, 파손 함수는 경고를 냈지만 `solve_laminated_plate`와 `solve_laminated_shell`은 아무 말도 하지 않았습니다. 이제 모두 거절합니다. 팽창하지 않는 층에는 0을 주십시오. [적층판](packages/galerkin/laminated_plate.md).
