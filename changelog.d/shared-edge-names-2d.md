# Fixed

## English

- `galerkin`, `simcase`: **the tertiary current distribution refuses a species flux where that species' concentration is prescribed, and two different concentrations on one edge.** Under two names on the same edges (a side and a selection on it), the flux was dropped, and of two concentrations, or of a `bulk` and a `prescribed_concentration`, only one held; which of two `prescribed_concentration` entries held followed their order. None of it was reported. **Check documents of `electrochemistry.tertiary2d` whose boundary names overlap: their results are not those of the conditions written.** [Electrochemistry](docs/packages/simcase/electrochemistry2d.md).
- `simcase`: **`thermal.steady2d` refuses `radiation` and `enclosure_radiation` on the same edges under two names.** The edges radiated by both models, twice; under one name this was refused already. A radiation, natural convection or enclosure entry given twice on an edge, or on an edge of prescribed temperature, is now refused with its document path. [Radiation exchange between surfaces](docs/packages/simcase/thermal_enclosure_radiation.md).
- `simcase`: **`em.electrostatics2d` and `em.electrostatics3d` refuse two different potentials on the same edges or faces.** The first name written decided. At a corner, where two names share only nodes (an edge in 3D), it still does. [2D](docs/packages/simcase/em_electrostatics2d.md), [3D](docs/packages/simcase/em_electrostatics3d.md).

## 한국어

- `galerkin`, `simcase`: **3차 전류 분포가 농도를 지정한 곳에 준 그 화학종의 유속과, 한 변에 준 서로 다른 두 농도를 거절합니다.** 같은 변을 두 이름(변과 그 위의 선택)으로 부르면 유속이 사라졌고, 두 농도 가운데, 또는 `bulk`와 `prescribed_concentration` 가운데 하나만 쓰였습니다. `prescribed_concentration` 둘 가운데 무엇이 쓰이는지는 적은 순서를 따랐습니다. 모두 알림이 없었습니다. **경계 이름이 겹치는 `electrochemistry.tertiary2d` 문서를 확인하세요. 그 결과는 적은 조건의 결과가 아닙니다.** [전기화학](packages/simcase/electrochemistry2d.md).
- `simcase`: **`thermal.steady2d`가 두 이름으로 같은 변에 준 `radiation`과 `enclosure_radiation`을 거절합니다.** 그 변은 두 모형으로 두 번 복사했습니다. 한 이름으로 주면 전부터 거절했습니다. 한 변에 두 번 주거나 온도를 지정한 변에 준 복사, 자연 대류, 면 사이 복사는 이제 문서 경로와 함께 거절합니다. [면 사이 복사 교환](packages/simcase/thermal_enclosure_radiation.md).
- `simcase`: **`em.electrostatics2d`와 `em.electrostatics3d`가 같은 변이나 면에 준 서로 다른 두 전위를 거절합니다.** 먼저 적은 이름이 전위를 정했습니다. 두 이름이 절점만(3D에서는 모서리만) 함께 갖는 곳에서는 지금도 먼저 적은 이름이 정합니다. [2D](packages/simcase/em_electrostatics2d.md), [3D](packages/simcase/em_electrostatics3d.md).
