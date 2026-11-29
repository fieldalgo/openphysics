# Added

## English

- `simcase`: **independent scikit-fem references for `joule.steady3d` and `thermal.transient3d`.** On the same mesh, scikit-fem P1 with its own assembly (consistent mass, backward Euler in the test) matches the potential, the Joule power density, the temperature, the terminal currents and the heat rates of both kinds within 6.1e-12 (gate 1e-9), on Studio card 2 and a three-layer stack, with and without an inward heat flux (Joule) and on Studio card 1 with a fixed face and insulated, and with inward heat flux and convection on card 1 on a three-layer stack anchored by convection alone, and on Studio card 2 on the builder route with the source switched off for two intervals (transient). [Reference comparisons](docs/reference-comparisons.md#3d-joule-heating-and-transient-heat).

## 한국어

- `simcase`: **`joule.steady3d`와 `thermal.transient3d`를 독립 scikit-fem 참조와 비교합니다.** 같은 메시 위에서 자체 조립(일관 질량, 시험 안의 후방 오일러)을 쓰는 scikit-fem P1이 두 종류의 전위, 줄 발열 밀도, 온도, 단자 전류, 열전달률과 6.1e-12 안으로 일치합니다(기준 1e-9). 줄 가열은 Studio 카드 2와, 유입 열유속이 있거나 없는 세 층 적층에서, 과도 열은 고정 면이 있는 Studio 카드 1과 단열 카드 1, 그리고 유입 열유속과 대류가 있는 카드 1과 대류만으로 고정한 세 층 적층, 두 구간 동안 열원을 끈 builder 경로의 Studio 카드 2에서 비교했습니다. [참조 비교](reference-comparisons.md#3d-줄-가열과-과도-열).
