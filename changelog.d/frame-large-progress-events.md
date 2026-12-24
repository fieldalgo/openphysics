# Added

## English

- `simcase`: **Large-displacement frame runs send progress events and can be ended by the caller.** `run(doc, on_event=callback)` now calls `callback` with `{"event": "state_converged", "state": k, "load_factor": λ}` after each converged state of a `mechanics.frame_large_displacement3d` path. A non-empty string the callback returns ends the path after that state, and the run raises `E-PATH-STOPPED` with the converged states in `error.partial` and that string as the reason. Results are unchanged without a callback. [Large-displacement frames](docs/packages/simcase/frame_large_displacement3d.md#results).

## 한국어

- `simcase`: **큰 변위 골조 실행이 진행 이벤트를 보내고, 호출한 쪽이 실행을 끝낼 수 있습니다.** 이제 `run(doc, on_event=callback)`은 `mechanics.frame_large_displacement3d` 경로의 수렴 상태마다 `{"event": "state_converged", "state": k, "load_factor": λ}`로 `callback`을 부릅니다. 콜백이 비어 있지 않은 문자열을 돌려주면 경로가 그 상태 다음에 끝나고, 실행은 수렴한 상태를 `error.partial`에 담고 그 문자열을 이유로 `E-PATH-STOPPED`를 냅니다. 콜백이 없으면 결과는 바뀌지 않습니다. [대변위 골조](packages/simcase/frame_large_displacement3d.md#결과).
