# Added

## English

- simcase: `joule.transient3d`, `thermoelectric.steady3d`, `thermoelectric.transient3d`, `electric.steady2d`, `joule.steady2d`, `joule.temperature2d` and the 2D chains of a multiphysics document now also warn of conductors that meet along an edge or at a point only (`W-CONTACT-WITHOUT-AREA`). A transient looks at every interval with a current and tells once; a thermoelectric document also counts a current that only a temperature difference drives. The answers are unchanged. See [conductors that meet along an edge or at a point](docs/packages/simcase/electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point).

## 한국어

- simcase: `joule.transient3d`, `thermoelectric.steady3d`, `thermoelectric.transient3d`, `electric.steady2d`, `joule.steady2d`, `joule.temperature2d`와 다중물리 문서의 2D 사슬도 변이나 점으로만 닿은 도체를 이제 경고합니다(`W-CONTACT-WITHOUT-AREA`). 과도 해석은 전류가 있는 구간을 모두 보고 한 번 알리며, 열전 문서는 온도 차만으로 흐르는 전류도 봅니다. 답은 바뀌지 않습니다. [변이나 점으로만 닿은 도체](packages/simcase/electric_steady3d.md#변이나-점으로만-닿은-도체)를 보십시오.
