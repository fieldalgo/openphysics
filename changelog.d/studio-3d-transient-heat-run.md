# Added

## English

- `simcase` Studio: **the 3D run takes `thermal.transient3d` documents (T1, server).**
  - `POST /api/model3d/run` takes them: `run_kinds` gains the row, and the refusals name the table's kinds through one function.
  - Studio's guards and the engine's refusals answer in Studio's words before anything starts.
  - A run over 20,000,000 temperature values is refused before any solve.
  - The solve runs in a spawn child, which **Cancel** ends and which takes the one child slot.
  - The record `thermal-transient3d-run-v1` keeps the engine summary as values (with `largest_gross_heat_rate`) and up to 12 surface frames. Each frame is float32 of the solve's temperature at its index.
  - `surface`, `cut`, `probe`, `extremes` and the exports take a study time index; `probe` with `time: "all"` and `export/probe.csv` give the series.
  - Finished runs held in memory are capped at 512 MiB, and the oldest are dropped first.

  [3D view, time dependent](docs/packages/simcase/studio_3d.md#time-dependent).

## 한국어

- `simcase` Studio: **3D 실행이 `thermal.transient3d` 문서를 받습니다(T1, 서버).**
  - `POST /api/model3d/run`이 이 문서를 받습니다. `run_kinds`에 행이 늘고, 거부 문구는 함수 하나로 표의 종류를 적습니다.
  - Studio의 가드와 엔진의 거부는 아무것도 시작하기 전에 Studio 문구로 답합니다.
  - 온도 값이 20,000,000개를 넘는 실행은 어떤 풀이보다 먼저 거부합니다.
  - 풀이는 **Cancel**이 끝내는 spawn 자식 프로세스에서 돌며 자식 자리 하나를 차지합니다.
  - 기록 `thermal-transient3d-run-v1`은 엔진 요약을 값으로(`largest_gross_heat_rate` 포함), 겉면 프레임을 12개까지 보관합니다. 각 프레임은 그 인덱스의 풀이 온도를 float32로 바꾼 값입니다.
  - `surface`, `cut`, `probe`, `extremes`와 내보내기는 연구 시각 인덱스를 받고, `time: "all"`인 `probe`와 `export/probe.csv`는 계열을 줍니다.
  - 메모리에 둔 끝난 실행은 512 MiB까지이며, 가장 오래된 것부터 버립니다.

  [3D 보기, 시간 의존](packages/simcase/studio_3d.md#시간-의존).
