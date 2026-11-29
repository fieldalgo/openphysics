# Fixed

## English

- Studio: a multiphysics run's summaries keep exact decimals as numbers, as the thermal routes do, so an authored 2.5 or 0.5 in the resolved inputs is the number 2.5, not the string `"2.5"`, in the run's reply and in the session files written from it. A session file saved before still opens and is read unchanged, strings included; nothing in it is rewritten. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- Studio: 다중물리 실행의 요약은 열 경로처럼 정확한 십진수를 수로 유지하므로, 해석된 입력에 작성된 2.5나 0.5는 실행의 응답과 그로부터 쓰는 세션 파일에서 문자열 `"2.5"`가 아니라 수 2.5입니다. 이전에 저장한 세션 파일도 그대로 열리며 문자열을 포함해 바뀌지 않고 읽히고, 그 안의 어떤 것도 다시 쓰지 않습니다. [작업 공간](packages/simcase/workspace.md).
