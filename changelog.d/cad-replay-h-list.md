# Added

## English

- Studio: **`cad_replay.replay(doc, for_mesh=True, h_list=[...])` asks the worker for several mesh sizes in one request.** It sends `--plc --h-list` and returns one result per size, in the list's order, each what `h_mm` set to that size returns, checked the same way. The request has the time limit of one size. A refusal of the whole request (the worker busy, missing or stopped at that limit) stands on every size. A list that is not 1 to 16 numbers, a list without `for_mesh`, or one given with `h_mm` is refused with `CAD_SCHEMA` at `/h_list` before the worker runs. A call without `h_list` is unchanged.

## 한국어

- Studio: **`cad_replay.replay(doc, for_mesh=True, h_list=[...])`가 한 요청으로 작업기에 여러 메시 크기를 묻습니다.** `--plc --h-list`를 보내고 목록 순서대로 크기마다 결과 하나를 돌려줍니다. 각 결과는 `h_mm`을 그 크기로 주었을 때와 같고, 같은 방식으로 검사합니다. 요청의 시간 한도는 크기 하나일 때와 같습니다. 요청 전체의 거부(작업기가 바쁨, 없음, 그 한도에서 멈춤)는 모든 크기에 똑같이 섭니다. 1~16개의 수가 아닌 목록, `for_mesh` 없는 목록, `h_mm`과 함께 준 목록은 작업기를 돌리기 전에 `/h_list`의 `CAD_SCHEMA`로 거부합니다. `h_list` 없는 호출은 그대로입니다.
