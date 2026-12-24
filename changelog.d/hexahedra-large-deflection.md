# Fixed

## English

- `simcase`: **documents on hexahedra are judged for large deflections, as on tetrahedra (`W-SMALL-STRAIN`).** A steel strip of 60 × 10 × 1 mm clamped at both ends deflected by 59.5 mm under 300 bar without a word. `mechanics.elasticity3d` with `mesh.element_type: "hexahedron"` now reports a body that turns or strains too far, or whose stretching changes the deflection by more than about 10 %, with the ratio; `mechanics.thermoelastic3d` reports the first two. A check that is too large to make is said. Results are unchanged ([small-strain theory](docs/packages/simcase/mechanics_elasticity3d.md#small-strain-theory)).
- `galerkin`: `hexahedra.estimate_large_deflection_hex_3d` estimates the large-deformation deflection of a `solve_elasticity_hex_3d` result from the strains of its own cells, and `displacement_gradients_hex_3d` gives the displacement gradients at their Gauss points ([large deflection](docs/packages/galerkin/large_deflection.md)).

## 한국어

- `simcase`: **육면체 문서의 큰 처짐도 사면체처럼 판단합니다(`W-SMALL-STRAIN`).** 양끝을 고정한 60 × 10 × 1 mm 강철 띠판이 300 bar에서 59.5 mm 처져도 말이 없었습니다. 이제 `mesh.element_type: "hexahedron"`인 `mechanics.elasticity3d`는 물체가 지나치게 돌거나 변형될 때, 그리고 늘어남이 처짐을 약 10 % 넘게 바꿀 때 그 비와 함께 알립니다. `mechanics.thermoelastic3d`는 앞의 둘을 알립니다. 너무 커서 확인하지 못하면 그렇다고 적습니다. 결과는 그대로입니다([작은 변형률 이론](packages/simcase/mechanics_elasticity3d.md#작은-변형률-이론)).
- `galerkin`: `hexahedra.estimate_large_deflection_hex_3d`가 `solve_elasticity_hex_3d` 결과의 대변형 처짐을 요소 자신의 변형률로 어림하고, `displacement_gradients_hex_3d`가 가우스 점의 변위 기울기를 줍니다([큰 처짐](packages/galerkin/large_deflection.md)).
