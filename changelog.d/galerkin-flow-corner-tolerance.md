# Fixed

## English

- `galerkin`: **a corner between a wall and an inlet profile no longer depends on the order of the tags.** The 2D Stokes setup, shared by Stokes, Navier–Stokes and the other 2D flow solvers, compares the two values given to a point on two prescribed-velocity tags to `1e-12` of the larger of the two or of the tag's largest speed. A wall given last with speed exactly 0, beside an inlet profile that ends at rounding (about 1e-15 m/s on a mesh turned by 0.3 rad), was refused as "two different values". The tolerance now uses the largest speed prescribed on the tags so far, this one included. Values 1e-9 of the peak speed apart are still refused. [Stokes flow](docs/packages/galerkin/stokes.md).

## 한국어

- `galerkin`: **벽과 입구 형상이 만나는 구석이 더 이상 태그 순서에 좌우되지 않습니다.** Stokes, Navier–Stokes와 다른 2D 유동 해석기가 함께 쓰는 2D Stokes 설정은 두 속도 지정 태그에 걸친 점의 두 값을 둘 중 큰 값이나 그 태그의 최대 속도의 `1e-12`로 비교합니다. 속도가 정확히 0인 벽을 마지막에 주고, 그 옆의 입구 형상이 반올림 크기(0.3 rad 돌린 메시에서 약 1e-15 m/s)로 끝나면 "two different values"로 거부되었습니다. 이제 허용치는 그 태그까지 지정한 태그들의 최대 속도를 씁니다. 최대 속도의 1e-9만큼 다른 값은 여전히 거부합니다. [Stokes 유동](packages/galerkin/stokes.md).
