# Added

## English

- galerkin: **2D transport of diluted species with reactions.** `galerkin.species_transport.solve_species_transport` solves N species on P1 triangles:
  - scalar, tensor or region-wise diffusion, and advection by a constant, callback or nodal velocity or a Stokes or Navier–Stokes result;
  - mass-action reactions with explicit orders and Arrhenius rate constants, surface reactions, mass transfer and inward fluxes;
  - element compositions, with reactions that do not conserve them refused by name;
  - a one-way heat of reaction for a heat solver;
  - steady Newton solves, or TR-BDF2 with fixed or error-controlled steps, and optional SUPG;
  - per-species and per-element balances read from the residual.

  It is validated against closed forms (Danckwerts, Thiele, linear networks, Fisher–KPP, Taylor–Aris, a rotating Gaussian), Robertson's kinetics against Radau, manufactured solutions and scikit-fem with the same discretization. One registered SUPG criterion (V8b, an outflow layer on a strip) is not met and is in the register; the same τ is nodally exact on a 1D line. V6, V7's temporal series and V8 are judged by hand with `studies/species_transport_long_cases.py`, outside required CI; the tests keep a short regression case of each. A velocity entering a tagged boundary without an inlet value is named by `InflowWithoutInletValueWarning` before the solve. The quantity registry adds `mass_transfer_coefficient`, `reaction_enthalpy` and `concentration_tolerance`. [Page](docs/packages/galerkin/species_transport.md).

## 한국어

- galerkin: **반응이 있는 희석 화학종의 2D 수송을 추가했습니다.** `galerkin.species_transport.solve_species_transport`는 P1 삼각형에서 N개 화학종을 풉니다.
  - 스칼라·텐서·영역별 확산, 그리고 상수·콜백·절점 속도 또는 Stokes·Navier–Stokes 결과에 의한 이류;
  - 명시 차수와 Arrhenius 속도 상수를 쓰는 질량작용 반응, 표면 반응, 물질 전달, 유입 플럭스;
  - 원소 조성. 이를 보존하지 않는 반응은 이름으로 거부합니다;
  - 열 해석기에 넘기는 단방향 반응열;
  - 정상 Newton 풀이, 또는 고정·오차 제어 스텝의 TR-BDF2, 그리고 선택적 SUPG;
  - 잔차에서 읽는 화학종별·원소별 수지.

  닫힌 꼴(Danckwerts, Thiele, 선형 반응망, Fisher–KPP, Taylor–Aris, 회전 가우스), Radau와 비교한 Robertson 반응, 제조해, 같은 이산화의 scikit-fem으로 검증했습니다. 등록한 SUPG 기준 하나(V8b, 띠 위의 유출 경계층)는 충족하지 못했으며 목록에 올렸습니다. 같은 τ는 1D 선에서 절점 정확합니다. V6, V7의 시간 계열, V8은 필수 CI 밖에서 `studies/species_transport_long_cases.py`로 사람이 돌려 판정하고, 시험에는 각각 짧은 회귀 경우를 남깁니다. 유입 값 없이 속도가 들어오는 태그 경계는 풀기 전에 `InflowWithoutInletValueWarning`으로 이름을 댑니다. 물리량 레지스트리에 `mass_transfer_coefficient`, `reaction_enthalpy`, `concentration_tolerance`를 더했습니다. [문서](packages/galerkin/species_transport.md).
