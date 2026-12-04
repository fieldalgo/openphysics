# Added

## English

- `simcase`: **an independent scikit-fem reference for `joule.transient3d`.** On the same mesh, scikit-fem P1 electric and heat operators, with backward Euler and the test's own Picard iteration on σ(T), match our temperature history, potentials, Joule density, terminal currents, stored heat and heat rates within 2.7e-10 (relative gate 1e-9, with a round-off floor for the fixed-face reaction). The cases are Studio card 2 with constant σ, convection and off intervals, and the documented insulated σ(T) bar. [Transient Joule heating in 3D](docs/packages/simcase/joule_transient3d.md#independent-reference-scikit-fem-on-the-same-mesh).

## 한국어

- `simcase`: **`joule.transient3d`를 독립 scikit-fem 참조와 비교합니다.** 같은 메시 위에서 scikit-fem P1 전기·열 연산자가 후방 오일러와 시험 자체의 σ(T) Picard 반복으로 우리 온도 이력, 전위, 줄 발열 밀도, 단자 전류, 저장 열, 열전달률과 2.7e-10 안으로 일치합니다(상대 기준 1e-9, 고정 면의 반력에는 반올림 오차 하한 적용). 경우는 상수 σ, 대류, 꺼진 구간이 있는 Studio 카드 2와 문서의 단열 σ(T) 막대입니다. [3D 과도 줄 가열](packages/simcase/joule_transient3d.md#독립-참조-같은-메시-위-scikit-fem).
