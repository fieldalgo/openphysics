# Changed

## English

- CAD meshing: **a sampling that runs into the request's limit now stops by itself and the request is refused for time by name** (`CAD_WORKER`, reason `timeout`, `during` `sampling`), 2 s before the server's limit, instead of being stopped by the server. The refusal is the same as for a sampling that has not the time to begin; stopping within the worker lets a request of several sizes (`--h-list`) keep the answers of the sizes before the one that ran out. Requests that finish in time are answered byte for byte as before.

## 한국어

- CAD 메시: **요청 한도에 닿은 표본은 이제 스스로 멈추고 요청은 이름 있는 시간 거부를 받습니다**(`CAD_WORKER`, 이유 `timeout`, `during` `sampling`). 서버가 멈추기 전, 서버 한도 2 s 앞에서 멈춥니다. 시작할 시간이 없는 표본과 같은 거부입니다; 작업기 안에서 멈추므로 여러 크기의 요청(`--h-list`)은 시간이 다 된 크기 앞의 크기들의 답을 지닐 수 있습니다. 시간 안에 끝나는 요청은 전과 바이트까지 같은 답을 받습니다.
