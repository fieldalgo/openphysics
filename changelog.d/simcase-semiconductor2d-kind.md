# Added

## English

- `simcase`: **2D semiconductor device documents**, type `semiconductor.steady2d`, through `galerkin.semiconductor.solve_drift_diffusion`.
  - **The document.**
    - A version 1 geometry with rect regions and segment contacts, meshed as a tensor grid. The grid's divisions are counted in exact rationals.
    - Doping as a region table or an erf junction; SRH and Auger per region.
    - Ohmic and gate contacts whose voltage lists are the bias sweep.
  - **Results.** Fields at the nodes for the equilibrium and each bias point. The summary and `iv.csv` give each contact's current with its rounding bound, and flag a current under that bound.
  - **Refusals.** Heterojunctions (a shared corner included), contacts on the wrong material or sharing a node, unequal voltage lists, statistics other than Boltzmann and values that would not be read are refused by code and path before any solve. A sweep that stops raises `E-SOLVE-STOPPED` with the failing and last converged points. `W-DEGENERATE` warns at 1e25 m⁻³.
  - **Validation.** The run equals the engine's own call bit for bit. Unit variants give the same bytes. The galerkin gates G1, G2, G3 and G10 hold through documents, and the stored DEVSIM diode holds to 1.0e-7 in current and 3.4e-14 V.
  - **Registered, not met.** The DEVSIM case's node coordinates differ from the record's by 2 ulp, not 1. The node limit is fixed at 50,000, with no `max_nodes` setting.

  `physmat` adds ten diagnostic codes and a document place for the doping concentrations, `work_function_difference` and `bias_step`. [2D semiconductor devices](docs/packages/simcase/semiconductor2d.md).

## 한국어

- `simcase`: `galerkin.semiconductor.solve_drift_diffusion`을 쓰는 **2D 반도체 소자 문서**, 형식 `semiconductor.steady2d`.
  - **문서.**
    - rect 영역과 segment 접촉이 있는 version 1 기하를 텐서 격자로 메시합니다. 격자 분할 수는 정확한 유리수로 셉니다.
    - 도핑은 영역 표나 erf 접합으로 적습니다. SRH와 Auger는 영역마다 지정합니다.
    - 옴 접촉과 게이트 접촉의 전압 목록이 바이어스 스윕입니다.
  - **결과.** 평형과 각 바이어스 점의 절점 필드. 요약과 `iv.csv`는 접촉마다 전류와 그 반올림 한계를 주고, 한계 아래의 전류를 표시합니다.
  - **거부.** 이종접합(모서리 공유 포함), 잘못된 재료 위나 절점을 함께 쓰는 접촉, 길이가 다른 전압 목록, Boltzmann이 아닌 통계, 읽히지 않을 값은 풀기 전에 코드와 경로로 거부합니다. 멈춘 스윕은 실패한 점과 마지막으로 수렴한 점을 적은 `E-SOLVE-STOPPED`를 냅니다. `W-DEGENERATE`는 1e25 m⁻³에서 경고합니다.
  - **검증.** 실행은 엔진을 직접 부른 결과와 비트까지 같습니다. 단위만 바꾼 문서는 같은 바이트를 줍니다. galerkin의 G1, G2, G3, G10 기준을 문서로도 만족하고, 저장된 DEVSIM 다이오드와 전류 1.0e-7, 전위 3.4e-14 V로 맞습니다.
  - **등록, 미충족.** DEVSIM 사례의 절점 좌표가 기록과 1 ulp가 아니라 2 ulp 다릅니다. 절점 제한은 50,000으로 고정이고 `max_nodes` 설정이 없습니다.

  `physmat`에 진단 코드 10개를 더하고, 도핑 농도, `work_function_difference`, `bias_step`에 문서 자리를 더합니다. [2D 반도체 소자](packages/simcase/semiconductor2d.md).
