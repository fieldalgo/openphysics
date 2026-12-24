# Added

## English

- `simcase`: **2D eddy-current documents say when the mesh or the time steps are too coarse.** `em.eddy_current_axisymmetric`, and `em.transient_eddy2d` with a sine drive, warn with `W-SKIN-DEPTH` below one surface element per skin depth. `em.transient_eddy2d` warns with `W-WAVEFORM-SAMPLING` below 25 steps in a period (40 with `backward_euler`), and when a coil switched onto a constant voltage rises within the first step or two. Results are unchanged. **Registered, not met:** with `backward_euler` 2 of 61 wrong documents stayed silent and 14 of 86 warned ones were right. [2D transient eddy currents](docs/packages/simcase/em_transient_eddy2d.md#validation).

## 한국어

- `simcase`: **2D 와전류 문서가 메시나 시간 단계가 너무 거칠 때 말합니다.** `em.eddy_current_axisymmetric`과 사인으로 구동하는 `em.transient_eddy2d`는 표면에 표피 깊이마다 요소가 하나보다 적으면 `W-SKIN-DEPTH`로 경고합니다. `em.transient_eddy2d`는 한 주기에 25걸음(`backward_euler`는 40걸음)보다 적거나, 상수 전압에 이은 코일의 전류가 첫 한두 걸음에 다 오르면 `W-WAVEFORM-SAMPLING`으로 경고합니다. 결과는 바뀌지 않습니다. **등록, 미충족:** `backward_euler`에서 틀린 문서 61개 중 2개가 조용했고, 경고한 86개 중 14개는 맞았습니다. [2D 과도 와전류](packages/simcase/em_transient_eddy2d.md#검증).
