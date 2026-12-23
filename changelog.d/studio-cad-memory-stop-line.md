# Added

## English

- Studio: a second-order run whose first solve was stopped at the memory limit now says so in its details (`solver.memory_stop`, version 16 section 15.5). A line before the solve path gives the limit, the resident peak when one was measured, and the preconditioner of the second solve, for example *The direct solve was stopped at the 2,048 MB memory limit (its resident peak 2,102 MB); the structure was solved again with the AMG iteration.* [Workspace](docs/packages/simcase/workspace.md#element-order-of-a-structural-study-version-16).

## 한국어

- Studio: 첫 풀이가 메모리 한도에서 멈춘 2차 실행은 이제 세부에 그 사실을 알립니다(`solver.memory_stop`, 버전 16 15.5절). 풀이 경로 앞의 한 줄이 한도, 잰 경우 최대 상주 메모리, 두 번째 풀이의 전처리를 보입니다. 예: *직접 분해 풀이가 메모리 한도 2,048 MB에서 멈춰(최대 상주 2,102 MB), 구조를 AMG 반복으로 다시 풀었습니다.* [작업 공간](packages/simcase/workspace.md#구조-스터디의-요소-차수버전-16).
