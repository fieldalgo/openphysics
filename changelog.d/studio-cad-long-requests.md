# Added

## English

- Studio: **long CAD requests are shown and can be stopped.** Reading a file's solids, rebuilding the model, writing a STEP file and meshing, once one takes longer than about a second, show a bar with what runs, its seconds and the longest the CAD worker may take for this file or model (the server's limits, unchanged). **Stop** ends the request with nothing imported and the model and its Undo unchanged: the server kills the CAD worker serving it (new route `POST /api/model3d/cad/tasks/{id}/cancel`, for requests sent with an `X-CAD-Task` id), which answers `CAD_WORKER` `cancelled` and frees its slot at once. A request that reaches its limit names the limit and suggests a simpler part or importing its solids from separate files. A model edit whose request failed or was stopped no longer leaves the 3D view waiting.

## 한국어

- Studio: **오래 걸리는 CAD 요청을 보여 주고 멈출 수 있습니다.** 파일의 솔리드 읽기, 모델 다시 만들기, STEP 파일 쓰기, 메시 생성이 약 1초를 넘으면, 무엇을 하는지, 걸린 초, 이 파일이나 모델에 CAD 작업기가 걸릴 수 있는 최대 시간(서버의 한도, 바꾸지 않음)을 막대에 보입니다. **멈추기**는 아무것도 가져오지 않고 모델과 실행 취소를 그대로 둔 채 요청을 끝냅니다. 서버가 그 요청의 CAD 작업기를 끝내며(새 경로 `POST /api/model3d/cad/tasks/{id}/cancel`, `X-CAD-Task` id를 실은 요청), 그 요청은 `CAD_WORKER` `cancelled`로 답하고 바로 슬롯을 비웁니다. 한도에 닿은 요청은 그 한도를 밝히고, 단순한 부품이나 솔리드를 파일 여러 개로 나눠 가져오기를 권합니다. 요청이 실패하거나 멈춘 모델 편집이 3D 보기를 기다림 상태로 남기지 않습니다.
