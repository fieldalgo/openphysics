# Changed

## English

- `simcase`: **a `thermal.transient_buoyant2d` step that fails early says what helps.** `E-STEP-STOPPED` for a step up to the third now also advises ramping the prescribed temperature over the first steps (as the glazing warm-up example does) or a shorter step. The glazing warm-up with its pane at 293.15 K from the start stops in step 1 with steps of 40 s and runs with steps of 3 s. [transient buoyant flow documents](docs/packages/simcase/transient_buoyant_flow.md).

## 한국어

- `simcase`: **일찍 실패한 `thermal.transient_buoyant2d` 걸음이 무엇이 도움이 되는지 알립니다.** 셋째 걸음까지의 `E-STEP-STOPPED`는 이제 처음 몇 걸음에 걸쳐 지정 온도를 서서히 올리거나(유리창 데우기 예제처럼) 더 짧은 걸음을 쓰라고도 권합니다. 유리판을 처음부터 293.15 K로 둔 유리창 데우기는 40 s 걸음이면 1번째 걸음에서 멈추고 3 s 걸음이면 풀립니다. [과도 부력 유동 문서](packages/simcase/transient_buoyant_flow.md).
