# Fixed

## English

- `simcase`: **a transient conjugate heat inlet no longer drains the solid beside it.** An inlet named on the fluid alone held its points on a solid at the inlet's temperature, as the steady kind did before its own repair: a 1 mm copper plate under water at 20 mm/s rose by 2.8 K instead of 14.9 K. The kind now gives the engine the steady kind's held temperatures, and judges `W-INLET-TEMPERATURE` and `W-INLET-CONDUCTION` at every output time against one scale for the run; a hot start raises neither. Settled, the plate rises as in `thermal.conjugate2d` to 3.6e-11. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **과도 공액 열전달의 입구가 옆의 고체에서 열을 빼내지 않습니다.** 유체에만 이름 붙인 입구가, 정상 종류가 고쳐지기 전처럼, 고체 위의 점을 입구 온도로 붙잡았습니다. 20 mm/s로 흐르는 물 아래 1 mm 구리판이 14.9 K 대신 2.8 K 올랐습니다. 이제 정상 종류가 붙잡는 온도를 엔진에 주고, `W-INLET-TEMPERATURE`와 `W-INLET-CONDUCTION`을 모든 출력 시각에서 실행의 척도 하나에 대어 판정합니다. 뜨거운 시작은 어느 것도 내지 않습니다. 정상 상태에서 판은 `thermal.conjugate2d`와 3.6e-11까지 같게 오릅니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
