# Changed

## English

- `simcase`: **the unsolved second-order heat refusal names its preconditioner as the run's solver line does.** It read "(amg preconditioner)", lowercase as the server writes it, while a solved run's line says "AMG". It now reads "(AMG preconditioner)", and in Korean "(AMG 전처리)" and "(대각 전처리)" for the diagonal one; another preconditioner is shown as the server names it. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **풀지 못한 2차 열 거부가 전처리 이름을 실행의 풀이 줄과 같이 적습니다.** 서버가 쓰는 대로 소문자 "(amg 전처리)"로 적혔는데, 푼 실행의 줄은 "AMG"라고 적습니다. 이제 "(AMG 전처리)", 대각 전처리는 "(대각 전처리)"로 적고, 다른 전처리는 서버가 적은 이름 그대로 보입니다. [작업 공간 안내](packages/simcase/workspace.md).
