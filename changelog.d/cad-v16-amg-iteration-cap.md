# Changed

## English

- `simcase`: **the CAD document version 16 contract gives the order 2 AMG iteration's lower cap and the `unsolved` message.** Section 15.4: on the AMG path the iteration cap is min(⌈100 n^(1/3)⌉, 2,500), the first solve taking three fifths of it, so a system the AMG iteration does not accept is refused within minutes instead of running into the time limit; the diagonal iteration, the heat solve and the factorization keep their caps. Section 15.6 quotes the refusal's message, which also suggests removing small features that keep the mesh fine. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16 계약이 2차 AMG 반복의 더 낮은 상한과 `unsolved` 메시지를 적습니다.** 15.4절: AMG 경로의 반복 상한은 min(⌈100 n^(1/3)⌉, 2,500)이고 첫 풀이가 그 5분의 3을 쓰므로, AMG 반복이 받아들이지 않는 계는 시간 한도에 걸리기 전에 몇 분 안에 거부됩니다. 대각 반복, 열 풀이, 분해는 상한이 그대로입니다. 15.6절은 거부의 메시지를 옮기며, 그 메시지는 메시를 잘게 만드는 작은 형상을 지우라고도 권합니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
