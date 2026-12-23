# Fixed

## English

- `galerkin`: **the shared time-data probe of the transient engines no longer cuts for data it cannot resolve by halving.** A callable of time that is zero up to rounding (`sin(t)**2 + cos(t)**2 - 1`) never resolved against its own scale, so every step was halved down to the floor and a run of 10 s was at t = 6e-7 s after a minute. The probe now halves an unresolved step itself, up to 10 levels; a datum for which more than a quarter of the sub-steps stay unresolved at every level (noise, or more than 256 switches in the step) is not cut for, and is warned only when its unresolved part exceeds the engine's tolerance. A datum that is not finite at a time the probe reads raises `ValueError` naming it and the time; the scale can be kept per region; 1,000 probe cuts of one datum in one output interval warn at once; a fixed run is judged at its end against the datum's largest value over the run.
- `galerkin`: **the time-data probe no longer says that a datum taken as noise changed when only its rounding spikes localize.** After a datum's 32-step window, a re-test that localizes warned even for spikes of 1e-16 (`sin(t)**2 + cos(t)**2 - 1` beside a real source on another species); it now warns only when the step's unresolved part also exceeds the datum's tolerance.

## 한국어

- `galerkin`: **과도 엔진들이 공유하는 시간 자료 탐침은 이분으로 분해할 수 없는 자료 때문에 더 이상 스텝을 자르지 않습니다.** 반올림까지 0인 시간의 호출 가능 객체(`sin(t)**2 + cos(t)**2 - 1`)는 자신의 크기에 대해 결코 분해되지 않았으므로 모든 스텝이 하한까지 반으로 잘렸고, 10 s 계산이 1분 뒤 t = 6e-7 s에 있었습니다. 이제 탐침은 분해되지 않은 스텝을 스스로 10단계까지 이분합니다. 모든 단계에서 하위 스텝의 4분의 1보다 많이 분해되지 않는 자료(잡음, 또는 스텝 안에서 256번보다 많이 바뀌는 자료)는 자르지 않고, 분해되지 않은 부분이 엔진의 허용오차를 넘을 때만 경고합니다. 탐침이 읽는 시각에 유한하지 않은 자료는 이름과 시각을 대는 `ValueError`를 일으키고, 크기는 영역마다 둘 수 있으며, 한 출력 구간에서 한 자료에 대한 탐침 자르기가 1,000번이면 바로 경고하고, 고정 계산은 끝에서 계산 전체의 가장 큰 자료 값에 대해 판정합니다.
- `galerkin`: **시간 자료 탐침은 잡음으로 다루는 자료의 반올림 돌출만 국소화될 때 더 이상 그 자료가 바뀌었다고 말하지 않습니다.** 자료의 32 스텝 창 뒤에 국소화되는 재검사는 1e-16의 돌출에도 경고했습니다(다른 화학종의 실제 원천 옆의 `sin(t)**2 + cos(t)**2 - 1`). 이제 스텝의 분해되지 않은 부분이 자료의 허용오차도 넘을 때만 경고합니다.
