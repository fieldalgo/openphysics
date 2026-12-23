# Added

## English

- `galerkin`: **a subsonic velocity inlet for 2D compressible flow**, `SubsonicVelocityInflow(prescribed_velocity, prescribed_temperature)` in `galerkin.compressible_flow`.
  - **Condition.** Both velocity components and the temperature are given. The pressure comes from inside, along the outgoing acoustic invariant with the inside entropy; the density from the pressure and the given temperature. It reflects sound with +1 at every subsonic Mach number, so with `SubsonicOutflow` at the other end the box is a quarter-wave resonator.
  - **Misuse.** A velocity that does not point into the domain, or a supersonic normal speed, is refused before the first step with the tag. Gas leaving through the inlet is counted in `velocity_inflow_backflow_edge_stages` and warned with the tag. A vacuum at the inlet raises `CompressibleFlowPositivityError`; nothing is clipped.
  - **Validation.** Gates were registered before the code, with one amendment. Met: the free stream (1e-15), the reflection coefficient (0.9996 and 0.998 at M 0.3 and 0.1), the given temperature behind a contact, the refusals, unit invariance (9.5e-14), bit-identical results without the condition, the ghost pressure against its formula. **Registered, not met:** one injected defect (the tangential velocity dropped) is not seen by its named gate, whose stream has no tangential part at the inlet; a free stream across the inlet sees it (post hoc). The cylinder gate VI4 is not run yet. [2D compressible flow](docs/packages/galerkin/compressible_flow.md#velocity-inlet-validation).

## 한국어

- `galerkin`: **2D 압축성 유동의 아음속 속도 입구**, `galerkin.compressible_flow`의 `SubsonicVelocityInflow(prescribed_velocity, prescribed_temperature)`.
  - **조건.** 두 속도 성분과 온도를 줍니다. 압력은 안쪽 엔트로피로 나가는 음향 불변량을 따라 안에서, 밀도는 압력과 주어진 온도에서 정합니다. 모든 아음속 Mach 수에서 소리를 +1로 반사하므로, 반대쪽이 `SubsonicOutflow`이면 상자는 1/4 파장 공명기입니다.
  - **오용.** 영역 안을 향하지 않는 속도나 초음속 법선 속도는 첫 걸음 전에 태그와 함께 거부합니다. 입구로 나가는 기체는 `velocity_inflow_backflow_edge_stages`에 세고 태그와 함께 경고합니다. 입구의 진공은 `CompressibleFlowPositivityError`를 냅니다. 아무것도 자르지 않습니다.
  - **검증.** 코드 전에 기준을 등록했고 개정이 하나 있습니다. 충족: 자유류(1e-15), 반사 계수(M 0.3, 0.1에서 0.9996, 0.998), 접촉면 뒤의 주어진 온도, 거부, 단위 불변성(9.5e-14), 조건이 없을 때 비트 동일, 유령 압력 공식. **등록, 미충족:** 주입 결함 하나(접선 속도 버림)를 이름 붙인 관문이 보지 못합니다. 그 관문의 흐름에는 입구에서 접선 성분이 없습니다. 입구를 가로지르는 자유류는 탐지합니다(사후). 원기둥 관문 VI4는 아직 돌리지 않았습니다. [2D 압축성 유동](packages/galerkin/compressible_flow.md#속도-입구-검증).
