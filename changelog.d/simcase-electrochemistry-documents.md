# Added

## English

- `simcase`: **2D electrochemistry documents.**
  - Two new types run `galerkin.electrochemistry` from a JSON document on a planar region mesh:
    - `electrochemistry.secondary2d`: the primary or secondary current distribution in an Ohmic electrolyte;
    - `electrochemistry.tertiary2d`: dilute species by Nernst–Planck or in a supporting electrolyte, steady or
      transient.
  - Both take Butler–Volmer and linear electrodes, porous electrodes, separators and bulk boundaries.
  - The summary gives each boundary's current (and its total over the depth), the charge and species balances,
    and the largest overpotential per electrode.
  - Every quantity takes a second unit (concentration in `mmol/cm^3`, which is mol/L).
  - The document result is bit-identical to a direct engine call. One textbook gate (Cottrell, ≤ 1e-3 at the
    levels first chosen) is registered, not met at 1.19e-3; a finer level meets it post hoc. One injected fault
    (the overpotential's sign) changes no output, since the summary gives the largest |η|; a post hoc test of the
    per-node η catches it.
  - [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md).

## 한국어

- `simcase`: **2D 전기화학 문서.**
  - 새 형식 두 개가 평면 영역 메시 위에서 JSON 문서로 `galerkin.electrochemistry`를 실행합니다:
    - `electrochemistry.secondary2d`: 옴 전해질의 1차 또는 2차 전류 분포;
    - `electrochemistry.tertiary2d`: Nernst–Planck이나 지지 전해질 속 희박 화학종, 정상 또는 과도.
  - 두 형식 모두 Butler–Volmer·선형 전극, 다공성 전극, 분리막, bulk 경계를 받습니다.
  - 요약은 경계마다의 전류(와 깊이에 대한 합계), 전하·화학종 균형, 전극마다의 최대 과전압을 줍니다.
  - 모든 물리량이 둘째 단위를 받습니다(농도는 `mmol/cm^3`, 곧 mol/L).
  - 문서 결과는 엔진 직접 호출과 비트 단위로 같습니다. 교과서 기준 하나(Cottrell, 처음 고른 수준에서 ≤ 1e-3)는
    1.19e-3으로 registered, not met이며, 더 고운 수준에서 사후로 충족합니다. 주입한 결함 하나(과전압의 부호)는
    요약이 가장 큰 |η|를 주므로 어떤 출력도 바꾸지 않으며, 사후에 더한 절점별 η 시험이 잡습니다.
  - [2D 전기화학](packages/simcase/electrochemistry2d.md).
