# Changed

## English

- `simcase` Studio: **the 3D run's one-job rule is stated as the server keeps it.** The docs said a run never starts while a mesh job runs. In fact a run whose mesh is kept needs no child process and solves beside a running mesh job, and only a run that needs a mesh is refused (429). The rule is one run at a time and one mesh child per server. Check Z2 pins it: while a mesh job runs, a kept-mesh run answers 200, reused, and finishes with no new child process; a run that needs a mesh answers 429 in the mesh job's words. No behaviour changes. [3D view, run](docs/packages/simcase/studio_3d.md#run).

## 한국어

- `simcase` Studio: **3D 실행의 작업 하나 규칙을 서버가 지키는 그대로 적습니다.** 문서는 메시 작업이 도는 동안 실행이 시작하지 않는다고 했습니다. 실제로는 메시를 보관한 실행이 자식 프로세스 없이 도는 메시 작업 옆에서 풀고, 메시가 필요한 실행만 거부합니다(429). 규칙은 한 번에 실행 하나, 서버마다 메시 자식 프로세스 하나입니다. 확인 Z2가 이를 고정합니다: 메시 작업이 도는 동안 보관 메시 실행은 200, 재사용으로 답하고 새 자식 프로세스 없이 끝나며, 메시가 필요한 실행은 메시 작업의 문구로 429에 답합니다. 동작은 바뀌지 않습니다. [3D 보기, 실행](packages/simcase/studio_3d.md#실행).
