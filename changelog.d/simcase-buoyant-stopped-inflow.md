# Fixed

## English

- `simcase`: **a stopped `thermal.buoyant2d` solve names the border where fluid enters without a temperature.** A through-flow reversed so that the fluid enters through its open side, which has no prescribed temperature, ended in `E-CONTINUATION-STOPPED` with the advice to raise `load_step_count` or `iteration_limit`; with a temperature on that side it solves. The error now looks at the engine's last iterate: when fluid enters through a border of the fluid without a prescribed temperature (the rule of `W-BACKFLOW-TEMPERATURE`), the message names it and advises a temperature there or a reversed flow; the code stays `E-CONTINUATION-STOPPED`. `galerkin`'s `BuoyantFlowConvergenceError` gains the attribute `last`, the last attempt's last iterate on the fluid sub-mesh; every result is unchanged. See [buoyant flow documents](docs/packages/simcase/buoyant_flow.md).

## 한국어

- `simcase`: **멈춘 `thermal.buoyant2d` 풀이가 온도 없이 유체가 들어오는 경계를 알립니다.** 지정 온도가 없는 열린 쪽으로 유체가 들어오도록 뒤집은 관통 유동은 `load_step_count`나 `iteration_limit`를 늘리라는 권고와 함께 `E-CONTINUATION-STOPPED`로 끝났습니다. 그쪽에 온도를 주면 풀립니다. 이제 오류가 엔진의 마지막 반복값을 봅니다. 지정 온도가 없는 유체 경계로 유체가 들어오면(`W-BACKFLOW-TEMPERATURE`의 규칙) 메시지가 그 경계를 알리고 그곳의 온도나 흐름 반전을 권합니다. 코드는 그대로 `E-CONTINUATION-STOPPED`입니다. `galerkin`의 `BuoyantFlowConvergenceError`에 마지막 시도의 마지막 반복값을 유체 부분 메시 위에 담은 속성 `last`가 생기며, 결과는 하나도 바뀌지 않습니다. [부력 유동 문서](packages/simcase/buoyant_flow.md) 참고.
