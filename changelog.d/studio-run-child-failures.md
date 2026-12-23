# Fixed

## English

- Studio: a 2D physics run whose meshing stopped at the mesher's limit of 300,000 points answered "The run failed unexpectedly; see the server log"; it is now the mesh bound, `E-MESH-COUNT` at `mesh.element_size`. A 2D physics or 3D frames run that fails otherwise now writes its traceback to the server log the message points to (nothing was written). [Studio: 2D physics](docs/packages/simcase/workspace.md#2d-physics).

## 한국어

- Studio: 메싱이 메시 생성기의 한도(점 300,000개)에서 멈춘 2D 물리 실행이 "The run failed unexpectedly; see the server log"라고 답했습니다. 이제 메시 한도, 곧 `mesh.element_size`의 `E-MESH-COUNT`입니다. 그 밖의 이유로 실패한 2D 물리나 3D frames 실행은 이제 메시지가 가리키는 서버 로그에 추적 기록을 씁니다(아무것도 쓰지 않았습니다). [Studio: 2D 물리](packages/simcase/workspace.md#2d-물리).
