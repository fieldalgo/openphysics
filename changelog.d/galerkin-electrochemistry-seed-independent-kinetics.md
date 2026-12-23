# Changed

## English

- `galerkin.electrochemistry`: a reaction with two or more ordered species now gives the same result in every process. Its species were taken from a set, so the order in which their derivative terms entered the Newton matrix followed Python's string hashing (`PYTHONHASHSEED`). Round-off then changed from one process to the next, and near a convergence edge so did the path: a single 50 s step of a porous electrode whose product speeds up its own reaction converged from 0 V under one seed and was restarted under another. The species are now taken in sorted order. Calls whose reactions have at most one ordered species are unchanged.

## 한국어

- `galerkin.electrochemistry`: 반응 차수가 있는 화학종이 둘 이상인 반응도 이제 어느 프로세스에서나 같은 결과를 줍니다. 그 화학종들을 집합에서 꺼냈기 때문에, 그 도함수 항이 Newton 행렬에 들어가는 순서가 Python의 문자열 해시(`PYTHONHASHSEED`)를 따랐습니다. 그래서 반올림이 프로세스마다 달랐고, 수렴의 경계 근처에서는 풀이 경로도 달랐습니다. 생성물이 제 반응을 빠르게 하는 다공 전극의 50 s 단일 단계는 어떤 시드에서는 0 V에서 수렴했고 다른 시드에서는 다시 시작했습니다. 이제 화학종을 이름 순으로 정렬해 씁니다. 반응 차수가 있는 화학종이 하나 이하인 호출은 바뀌지 않습니다.
