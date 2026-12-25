# Fixed

## English

- simcase, galerkin: **frequencies of 3D documents with `connections` that are much too high are told** — `mechanics.modes3d` with links, springs or point masses takes linear tetrahedra only, and gave `W-P1-LOCKING` only for long, thin bodies. The shipped `motor_bracket_modes` gave 593.8 Hz without a word where the answer is 410 Hz. It now gets the warning of the other modal documents, with the approximate error and the advice to use smaller elements; the results do not change. The warning for thin bodies no longer recommends a ten-node solve that does not exist. The page of the example gives the error at four element sizes. `galerkin.structural_connections3d.solve_connected_modes_3d` gives a `LockingWarning`. [How accurate it is](docs/packages/simcase/mechanics_connections3d.md#how-accurate-is-a-bolted-joint).

## 한국어

- simcase, galerkin: **`connections`가 있는 3D 문서의 진동수가 지나치게 높으면 알림** — 링크, 스프링, 점 질량이 있는 `mechanics.modes3d`는 1차 사면체만 받는데, `W-P1-LOCKING`은 길고 얇은 물체에만 났습니다. 배포 예제 `motor_bracket_modes`는 답이 410 Hz인데 아무 말 없이 593.8 Hz를 냈습니다. 이제 다른 진동수 문서와 같은 경고를 내고, 어림한 오차와 함께 요소를 줄이라고 알려 줍니다. 결과는 바뀌지 않습니다. 얇은 물체의 경고는 있지도 않은 10절점 풀이를 더는 권하지 않습니다. 예제의 페이지에 네 요소 크기의 오차를 적었습니다. `galerkin.structural_connections3d.solve_connected_modes_3d`는 `LockingWarning`을 냅니다. [정확도](packages/simcase/mechanics_connections3d.md#볼트-이음은-얼마나-정확한가).
