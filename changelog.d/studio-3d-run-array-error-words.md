# Fixed

## English

- `simcase` Studio: **a 3D run whose kept mesh arrays are refused says why.** When `simcase.mesh3d_from_arrays` refused the arrays (for example, arrays made from other geometry and mesh blocks), the run's error handler read the mesh before it existed. The run then ended with the generic "The run failed unexpectedly; the server log has the details." It now ends with the refusal's own words. Check Z3: a forced `ValueError` from `mesh3d_from_arrays` ends the run with exactly that message. [3D view, run](docs/packages/simcase/studio_3d.md#run).

## 한국어

- `simcase` Studio: **보관 메시 배열을 거부당한 3D 실행이 이유를 말합니다.** `simcase.mesh3d_from_arrays`가 배열을 거부하면(예: 다른 형상·메시 블록으로 만든 배열) 실행의 오류 처리가 메시가 생기기 전에 그것을 읽었습니다. 그래서 실행이 일반적인 "The run failed unexpectedly; the server log has the details."로 끝났습니다. 이제 거부의 문구 그대로 끝납니다. 확인 Z3: `mesh3d_from_arrays`가 일부러 낸 `ValueError`로 실행이 정확히 그 메시지로 끝납니다. [3D 보기, 실행](packages/simcase/studio_3d.md#실행).
