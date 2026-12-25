# Fixed

## English

- `galerkin`, `simcase`: **K_II and K_III at the ends of a flat elliptical crack in shear.** `galerkin.fracture3d.crack_front_integrals` took tubes whose elements reach the front's centre of curvature, where its auxiliary fields are singular: K_II and K_III there were up to 1.5 times the front's largest K off, without a word when one tube was given. The call now warns with `CrackCurvatureWarning`. `mechanics.crack3d` takes a smaller tube, or names an element size. Other results keep their bits. [Choosing the radii](docs/packages/galerkin/fracture3d.md#choosing-the-radii).

## 한국어

- `galerkin`, `simcase`: **전단을 받는 납작한 타원 균열 끝의 K_II와 K_III.** `galerkin.fracture3d.crack_front_integrals`가 앞면의 곡률 중심까지 요소가 닿는 관을 받았습니다. 보조장이 거기서 특이하므로 K_II와 K_III가 앞면에서 가장 큰 K의 1.5배까지 틀렸고, 관을 하나만 주면 아무 말도 없었습니다. 이제 그런 호출은 `CrackCurvatureWarning`으로 알립니다. `mechanics.crack3d`는 더 작은 관을 쓰거나 요소 크기를 적어 줍니다. 다른 결과는 비트까지 그대로입니다. [반지름 고르기](packages/galerkin/fracture3d.md#반지름-고르기).
