# Changed

## English

- `simcase` Studio CAD: **the replay for meshing (the worker's `--plc` request) may take 30 s plus 3 s per MiB of file text, instead of 20 s.** The other worker requests (replay, upgrade, STEP export) keep 20 s. The 400-face sweep model F = 400 replays in 16.4 to 21.8 s: 21.7 s on the CI runner and 21.8 s on macOS, with one CI run refused at 20 s. The user approved the change for stage 7c.

## 한국어

- `simcase` Studio CAD: **메시용 replay(작업기의 `--plc` 요청)의 한도를 20초에서 30초 + 파일 텍스트 MiB당 3초로 늘립니다.** 다른 작업기 요청(replay, upgrade, STEP export)은 20초를 유지합니다. 면 400개 sweep 모형 F = 400의 replay는 16.4–21.8초 걸립니다. CI 실행기에서 21.7초, macOS에서 21.8초였고, CI 실행 한 번은 20초에서 거부되었습니다. 7c단계에서 사용자가 이 변경을 승인했습니다.
