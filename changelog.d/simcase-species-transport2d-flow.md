# Added

## English

- simcase: **`species.transport2d` takes a `flow` block**, a Stokes or Navier–Stokes flow the document solves, as `thermal.conjugate2d` does. The flow is solved once, steady, before the species (one way: the concentration changes neither density nor viscosity), on the region mesh after flow2d's corner split, and the species are solved on the same mesh with its P2 velocity, also at the outlet. Its refusals and `I-DEFAULT-BOUNDARY` are at paths inside the block; `fields.npz` gains `edges`, `velocity` and `pressure`. The summary reports, without gating, the largest |div u_h|·h/U and where it sits, the divergence term per species, the net volume flow and the largest cell Péclet number. Example: `species_channel_stokes_reactor`; its registered closure gate (1e-10 of the largest balance term) is not met at 1.95e-10 to 2.46e-10, the Newton stopping residual. [Page](docs/packages/simcase/species_transport2d.md#the-flow-block).

## 한국어

- simcase: **`species.transport2d`가 `flow` 블록을 받습니다.** `thermal.conjugate2d`처럼 문서가 Stokes 또는 Navier–Stokes 흐름을 풉니다. 흐름은 화학종보다 먼저 정상 상태로 한 번만 풀며(한 방향: 농도는 밀도도 점성도 바꾸지 않습니다), flow2d의 모서리 분할을 거친 영역 격자에서 풀고, 화학종은 같은 격자에서 출구를 포함해 그 P2 속도로 풉니다. 거부와 `I-DEFAULT-BOUNDARY`는 블록 안의 경로에 붙고, `fields.npz`에 `edges`, `velocity`, `pressure`가 더해집니다. 요약은 기준 없이 가장 큰 |div u_h|·h/U와 그 위치, 화학종별 발산 항, 순 체적 유량, 가장 큰 셀 Péclet 수를 보고합니다. 예제: `species_channel_stokes_reactor`. 등록한 closure 기준(가장 큰 수지 항의 1e-10)은 1.95e-10~2.46e-10(Newton 정지 잔차)으로 충족하지 못했습니다. [문서](packages/simcase/species_transport2d.md#흐름-블록).
