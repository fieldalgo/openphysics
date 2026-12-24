# Fixed

## English

- `simcase`: **`thermoelectric.steady3d` tells when a current or voltage may have no steady state.** With a resistivity that rises with temperature, a leg of two elements was answered up to 1.4 times the largest current that has one. The warning `W-THERMAL-RUNAWAY` now appears where the mesh is too coarse to place that end. The results are unchanged. [No steady state](docs/packages/simcase/thermoelectric3d.md#no-steady-state).

## 한국어

- `simcase`: **`thermoelectric.steady3d`가 전류나 전압에 정상 상태가 없을 수 있으면 알립니다.** 저항이 온도에 따라 느는 다리를 요소 둘로 풀면, 정상 상태가 있는 가장 큰 전류의 1.4배까지도 답이 나왔습니다. 이제 메시가 거칠어 그 끝을 알 수 없으면 `W-THERMAL-RUNAWAY`가 뜹니다. 결과는 그대로입니다. [정상 상태가 없는 경우](packages/simcase/thermoelectric3d.md#정상-상태가-없는-경우).
