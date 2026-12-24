# Fixed

## English

- `simcase` Studio CAD tests: **the time refusal's test waits for the run it cancels.** A cancelled run's thread goes on to its next step, so the run that the test of F = 400 starts and cancels went on counting its tetrahedra in the tests after it, and the test that counts the checks before meshing (`test_studio_cad_mesh_counts.py`) saw one count too many when it ran next. The test now waits for the cancelled run to end. [CAD document version 16 section 24](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD 시험: **시간 거부의 시험은 취소한 실행이 끝나기를 기다립니다.** 취소된 실행의 스레드는 다음 단계로 나아가므로, F = 400 시험이 시작하고 취소한 실행이 그 뒤의 시험에서 사면체를 계속 셌습니다. 그래서 메시 전 검사를 세는 시험(`test_studio_cad_mesh_counts.py`)이 바로 다음에 돌면 셈을 하나 더 보았습니다. 이제 시험은 취소된 실행이 끝나기를 기다립니다. [CAD 문서 버전 16 24절](packages/simcase/cad_document_v16.md).
