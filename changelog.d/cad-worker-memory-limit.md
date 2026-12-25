# Added

## English

- `simcase` Studio: **the CAD worker has a memory limit: half of the computer's memory**, or half of the container's limit where that is smaller. A request whose worker needs more is ended and refused with `CAD_WORKER` `memory`, with the limit and the memory used, and the model is unchanged; before, one small file or a large assembly could take all of the computer's memory. `OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB` sets another limit in MB, or `off` for none. No public part comes near the limit on a computer of 8 GB. The limit does not cover meshing, the solves or the server's own reading of a large reply (CAD document version 16 section 30).

## 한국어

- `simcase` Studio: **CAD 작업기에 메모리 한도가 생겼습니다. 컴퓨터 메모리의 절반**이고, 컨테이너의 한도가 더 작으면 그 절반입니다. 작업기가 더 많이 쓰는 요청은 끝내고 `CAD_WORKER` `memory`로 거부하며, 한도와 쓴 메모리를 알립니다. 모델은 그대로입니다. 전에는 작은 파일 하나나 큰 조립체가 컴퓨터의 메모리를 모두 쓸 수 있었습니다. `OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB`로 한도를 MB 단위로 바꾸거나 `off`로 없앨 수 있습니다. 8 GB 컴퓨터에서 공개 부품은 한도 근처에도 가지 않습니다. 메시 만들기, 풀이, 큰 응답을 읽는 서버 자신의 메모리는 다루지 않습니다(CAD 문서 버전 16 30절).
