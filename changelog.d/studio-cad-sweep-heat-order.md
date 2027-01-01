# Fixed

## English

- Studio CAD: **a sweep of steady heat runs takes the steady heat's element order.** A sweep without a base study ran its points at first order even when the steady heat's **Element order** said second; Studio now sends that order with the sweep's run and its estimate (version 16 section 28.1), says it in the study panel, shows *second order* on the sweep's card when its points were solved so, and reruns a point at the sweep's order. Left at first order, the sweep sends no order and gives the same record as before; a sweep over a base study keeps that study's own order. [Studio workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- Studio CAD: **정상 열해석 실행의 스윕이 정상 열해석의 요소 차수를 씁니다.** 기준 스터디가 없는 스윕은 정상 열해석의 **요소 차수**가 2차여도 점을 1차로 풀었습니다. 이제 Studio는 스윕의 실행과 추정에 그 차수를 보내고(버전 16 28.1절), 스터디 패널에서 알리며, 점들을 2차로 풀었으면 스윕 카드에 *2차*라고 보이고, 점을 다시 실행할 때도 스윕의 차수를 씁니다. 1차로 두면 스윕은 차수를 보내지 않아 전과 같은 기록을 줍니다. 기준 스터디가 있는 스윕은 그 스터디의 차수를 그대로 씁니다. [Studio 작업 공간 안내](packages/simcase/workspace.md).
