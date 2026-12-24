# Fixed

## English

- `galerkin`: **buckling of a large frame with many equal load factors no longer stops with SciPy's `ArpackNoConvergence`.** Above 3,000 unknowns, a frame of identical columns or a symmetric tower could stop there, or with ARPACK's error 3 among hundreds of equal factors. The solve now searches again in a wider space, and counts the factors so that no copy is left out. If it still stalls, a `ValueError` says how many of the factors found are equal and what to change. A frame of more than 3,000 unknowns that is a mechanism says so within seconds; with many identical parts it could search for minutes, or end with `Factor is exactly singular`.
- `galerkin`: the other mode and buckling solves, from cavities and waveguides to shells, search again in the same way and say what to change instead of passing on SciPy's error. Results of solves that converged before are the same to the bit, except for large frames whose search took more than 1,000 restarts: their load factors change by rounding.

## 한국어

- `galerkin`: **같은 하중 계수가 많은 큰 골조의 좌굴이 SciPy의 `ArpackNoConvergence`로 멈추지 않습니다.** 미지수가 3,000개를 넘으면 똑같은 기둥들이나 대칭인 탑에서 멈출 수 있었습니다. 같은 계수가 수백 개면 ARPACK의 오류 3으로 멈추기도 했습니다. 이제 더 넓은 공간에서 다시 찾고, 빠진 것이 없도록 계수의 개수를 셉니다. 그래도 멈추면 `ValueError`가 찾은 계수 가운데 몇 개가 같은지와 무엇을 바꾸면 되는지 말합니다. 미지수가 3,000개를 넘는 골조가 메커니즘이면 몇 초 안에 그렇게 말합니다. 전에는 똑같은 부분이 많으면 몇 분씩 찾거나 `Factor is exactly singular`로 끝날 수 있었습니다.
- `galerkin`: 공동과 도파관부터 껍데기까지 다른 모드와 좌굴 풀이도 같은 방식으로 다시 찾고, SciPy의 오류를 그대로 보내지 않고 할 일을 말합니다. 전에 수렴하던 풀이의 결과는 비트까지 같습니다. 탐색에 재시작이 1,000번 넘게 들던 큰 골조만 예외이며, 하중 계수가 반올림만큼 바뀝니다.
