# Fixed

## English

- `simcase`: **`mechanics.thermoelastic3d` on hexahedra reports coarse elements where convection meets a fixed temperature (`W-CONVECTION-CORNER`), as on tetrahedra.** It was silent there although such elements let through too much heat. Results are unchanged ([limits](docs/packages/simcase/mechanics_elasticity3d.md#hexahedra)).

## 한국어

- `simcase`: **육면체의 `mechanics.thermoelastic3d`도 대류가 고정 온도와 만나는 곳의 거친 요소를 사면체처럼 알립니다(`W-CONVECTION-CORNER`).** 그런 요소는 열을 지나치게 통과시키는데 육면체에서는 말이 없었습니다. 결과는 그대로입니다([한계](packages/simcase/mechanics_elasticity3d.md#육면체)).
