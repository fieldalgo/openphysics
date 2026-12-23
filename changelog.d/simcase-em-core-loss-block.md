# Added

## English

- `simcase`: **`core_loss` block** in `em.eddy_current2d` and `em.transient_eddy2d`: the Steinmetz or Bertotti loss of named core regions through `galerkin.core_loss`, at each frequency or over the last period of a run in time. The transient window, the gap between its ends and the change from the period before are reported, and a field that has not settled is warned about (`W-PERIODIC-STATE`) or refused. A table drive that does not repeat after the period is refused, and time steps that miss its corners are warned about (`W-WAVEFORM-SAMPLING`). Regions that conduct in the solve are refused. Results equal direct engine calls bit for bit; documents without the block give the same bytes as before. [Core loss](docs/packages/simcase/em_eddy_current2d.md#core-loss).
- `physmat`: result quantities `core_loss` and `core_loss_per_depth`; the loss-law coefficients and `period` can be written in documents; diagnostic codes `W-PERIODIC-STATE` and `W-WAVEFORM-SAMPLING`.

## 한국어

- `simcase`: `em.eddy_current2d`와 `em.transient_eddy2d`의 **`core_loss` 블록**. 이름을 적은 철심 영역의 Steinmetz 또는 Bertotti 손실을 `galerkin.core_loss`로 주파수마다, 또는 시간 영역 실행의 마지막 주기에서 구합니다. 과도 해석에서는 쓴 구간, 양 끝의 차이, 앞 주기에서 바뀐 정도를 적고, 정착하지 않은 장은 경고하거나(`W-PERIODIC-STATE`) 거부합니다. 주기대로 되풀이되지 않는 표 구동은 거부하고, 시간 걸음이 표의 꺾임점을 놓치면 경고합니다(`W-WAVEFORM-SAMPLING`). 풀이에서 전기가 통하는 영역은 거부합니다. 결과는 엔진을 직접 부른 값과 비트까지 같고, 블록이 없는 문서의 결과는 전과 바이트까지 같습니다. [철손](packages/simcase/em_eddy_current2d.md#철손).
- `physmat`: 결과 물리량 `core_loss`와 `core_loss_per_depth`. 손실 법칙의 계수와 `period`를 문서에 적을 수 있습니다. 진단 코드 `W-PERIODIC-STATE`와 `W-WAVEFORM-SAMPLING`을 더했습니다.
