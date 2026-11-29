# Changed

## English

- Docs: the measured insulator ladders of `joule.steady3d` and `joule.transient3d` say which way round they were measured. The two-layer rod of the transient page runs to a conductivity ratio of 1e21 with the oxide at the far end from the datum terminal. With the oxide next to the datum terminal it fails from about 1e5 (10 S/m, 0.1 m): with the named refusal from 1e6 up, and with the solver's power-balance error below that. The steady "about 1e6" is the three-layer stack's number, not a general limit. The datum terminal is the one holding the lowest-numbered fixed-potential node, which the user does not choose. [Transient Joule heating in 3D](docs/packages/simcase/joule_transient3d.md#limits).

## 한국어

- 문서: `joule.steady3d`와 `joule.transient3d`의 절연체 측정이 어느 방향으로 측정했는지 밝힙니다. 과도 쪽 두 층 막대는 산화물이 기준 단자에서 먼 끝에 있을 때 전도도 비 1e21까지 실행됩니다. 산화물이 기준 단자 옆에 있으면 약 1e5부터 실패합니다(10 S/m, 0.1 m). 1e6부터는 이름 붙은 거부로, 그 아래에서는 풀이기의 전력 수지 오류로 실패합니다. 정상 쪽 "약 1e6"은 세 층의 수치이지 일반적인 한계가 아닙니다. 기준 단자는 번호가 가장 작은 고정 전위 노드를 가진 단자이며, 사용자가 고르지 않습니다. [3D 과도 Joule 가열](packages/simcase/joule_transient3d.md#한계).
