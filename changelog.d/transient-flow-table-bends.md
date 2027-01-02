# Fixed

## English

- `simcase`: `W-TIME-STEP` of the transient flow documents no longer takes an isolated point of a time table for an error of the steps. The differences of the velocity's rate across a table point that lies at least 3 steps from the table's other points inside the run are held back. On 360 random documents driven by tables, it spoke up for 3 of the 35 within 1 % where it did for 9; it misses 2 of the 203 more than 5 % off (walls sped up by a ramp on 8 steps, 5.7 and 7.3 % off) that it named before: registered, not met. The results do not change. See [long steps](docs/packages/simcase/transient_flow.md#results).

## 한국어

- `simcase`: 과도 유동 문서의 `W-TIME-STEP`이 시간 표의 고립된 점을 단계의 오차로 세지 않습니다. 실행 안쪽에서 표의 다른 점들과 3단계 이상 떨어진 점을 가로지르는 속도 변화율의 차분은 보류합니다. 표가 구동하는 무작위 문서 360개에서 1 % 안인 35개 가운데 울린 것이 9개에서 3개로 줄었고, 전에는 알렸던 5 % 넘게 틀린 203개 가운데 2개(8단계에서 경사로 빨라지는 벽, 5.7 %와 7.3 %)를 놓치므로 등록 후 미충족입니다. 결과는 바뀌지 않습니다. [긴 단계](packages/simcase/transient_flow.md#결과)를 보십시오.
