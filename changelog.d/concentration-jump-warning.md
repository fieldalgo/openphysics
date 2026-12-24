# Added

## English

- `simcase`: **`W-CONCENTRATION-JUMP` warns where two boundaries at different concentrations meet with no gap**, in `species.transport2d` and `electrochemistry.tertiary2d`. The diffusive inflow of each changes by the same amount at every halving of the element, with opposite signs, so it is a value of the mesh; their sum is not affected. An inlet beside a wall held at another concentration gets it. Results do not change, and no shipped example warns. [Species transport](docs/packages/simcase/species_transport2d.md#results).

## 한국어

- `simcase`: **농도가 다른 두 경계가 틈 없이 맞닿으면 `W-CONCENTRATION-JUMP`가 경고합니다.** `species.transport2d`와 `electrochemistry.tertiary2d`에 붙습니다. 각 경계의 확산 유입이 요소를 반으로 줄일 때마다 같은 양만큼 서로 반대 부호로 바뀌므로 메시의 값이며, 둘의 합은 영향을 받지 않습니다. 다른 농도로 고정한 벽 옆의 입구에도 붙습니다. 결과는 바뀌지 않으며, 경고가 뜨는 배포 예제는 없습니다. [화학종 수송](packages/simcase/species_transport2d.md#결과).
