# Added

## English

- `galerkin`: **Axisymmetric inductance of a loop current (`H_phi`).** The new public module `galerkin.axisymmetric_inductance` gives `solve_axisymmetric_inductance`, the inductance (H), field and direct-current resistance (Ohm) of a current that flows in the (r, z) plane of a body of revolution: a via barrel, its plates and a coaxial return. Current-free regions hold `psi = r H_phi` at `I/(2 pi)` inside the loop and 0 outside, with `int 1/r` integrated exactly; conductors are solved at direct current with P1 `H_phi` (or taken as perfect conductors). Region permeabilities are linear and real. Validated against closed forms for a solid wire (exact), perfect-conductor coaxes with permeability splits (exact) and a direct-current coax with a thick outer conductor (second order), with bounds on a via loop. No frequency dependence, plate-pair resonance or non-axisymmetric return. [Axisymmetric inductance](docs/packages/galerkin/axisymmetric_inductance.md).

## 한국어

- `galerkin`: **고리 전류의 축대칭 인덕턴스(`H_phi`).** 새 공개 모듈 `galerkin.axisymmetric_inductance`의 `solve_axisymmetric_inductance`는 회전체의 (r, z) 평면 안을 흐르는 전류(비아 barrel, 판, 동축 귀환)의 인덕턴스(H), 자기장, 직류 저항(Ohm)을 줍니다. 전류 없는 영역은 `psi = r H_phi`를 고리 안 `I/(2 pi)`, 밖 0으로 두고 `int 1/r`을 정확히 적분하며, 도체는 직류 P1 `H_phi`로 풀거나 완전 도체로 둡니다. 영역별 투자율은 선형 실수입니다. 속도체(정확), 투자율 분할 완전 도체 동축(정확), 두꺼운 외도체 직류 동축(2차)의 닫힌 꼴과 비아 고리의 경계로 검증했습니다. 주파수 의존, 판 쌍 공진, 비축대칭 귀환은 없습니다. [축대칭 인덕턴스](packages/galerkin/axisymmetric_inductance.md).
