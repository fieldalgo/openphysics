# Added

## English

- `mechanics.thermoelastic3d`, alone and in a multiphysics document, warns with `W-THERMAL-BUCKLING` when a thin part buckles before it reaches its temperature. Before, a copper strip of 40 × 8 × 0.5 mm between two walls, warmed by 60 K, gave a deflection of 0.006 mm without a word, though it buckles at about 30 K and stands out by 0.6 mm. The message gives that temperature change, the place and what to do. The force of a fluid on the part stays as it is in this factor. The check works on ten-node tetrahedra of the same mesh whatever elements the run has, and solves nothing for a part that is not thin or not compressed; where it cannot finish, `W-CHECK-FAILED` says so for a part near buckling. Results are unchanged, bit for bit. See [Buckling of a thin part](docs/packages/simcase/mechanics_thermoelastic3d.md#buckling-of-a-thin-part).

## 한국어

- `mechanics.thermoelastic3d`는 단독으로도 다중물리 문서 안에서도, 얇은 부품이 그 온도에 이르기 전에 좌굴하면 `W-THERMAL-BUCKLING`을 냅니다. 전에는 두 벽 사이의 40 × 8 × 0.5 mm 구리 띠를 60 K 데우면 아무 말 없이 처짐 0.006 mm를 냈는데, 실제로는 약 30 K에서 좌굴해 0.6 mm 튀어나옵니다. 메시지는 그 온도 변화와 자리, 할 일을 적습니다. 이 계수에서 부품에 작용하는 유체의 힘은 그대로입니다. 검사는 실행의 요소가 무엇이든 같은 메시의 10절점 사면체로 하며, 얇지 않거나 눌리지 않는 부품은 다시 풀지 않습니다. 검사를 마치지 못하면 좌굴에 가까운 부품에서 `W-CHECK-FAILED`가 이를 알립니다. 결과는 비트까지 같습니다. [얇은 부품의 좌굴](packages/simcase/mechanics_thermoelastic3d.md#얇은-부품의-좌굴)을 보십시오.
