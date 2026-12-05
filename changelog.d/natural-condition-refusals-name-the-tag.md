# Changed

## English

- `galerkin`: **2D natural-condition refusals name the boundary edge tag.** A heat flux, convection, current or traction selected on an edge that is not exterior, malformed, zero-length or repeated, a traction of the wrong shape, and an axisymmetric flux or heat transfer coefficient on the symmetry axis were refused without saying which tag. The same `ValueError`, in the same cases and with the same wording, now ends with the tag, as in `(convection tag 'seam')`; a repeated edge also names the tag that already holds it. [Thermal flux and Robin](docs/packages/galerkin/thermal_flux_robin.md), [traction](docs/packages/galerkin/elasticity_traction.md).

## 한국어

- `galerkin`: **2D 자연 경계 조건 거부가 경계 edge tag를 밝힙니다.** 외부가 아니거나 형식이 잘못되었거나 길이 0이거나 반복된 edge에 고른 열 flux, convection, 전류, traction, shape가 잘못된 traction, 축대칭에서 대칭축 위의 flux나 열전달 계수는 어느 tag인지 밝히지 않고 거부되었습니다. 같은 경우에 같은 문구의 같은 `ValueError`가 이제 `(convection tag 'seam')`처럼 tag로 끝나고, 반복된 edge는 그 edge를 이미 가진 tag도 밝힙니다. [열 flux와 Robin](packages/galerkin/thermal_flux_robin.md), [traction](packages/galerkin/elasticity_traction.md).
