# Added

## English

- `simcase`: **`mechanics.plate2d` and `mechanics.shell3d`, static plates and shells on a rectangle document.**
  - A plate is its rectangle. Without `layers` it is solved as galerkin's isotropic Reissner–Mindlin plate; with `layers` as the laminated plate.
  - A shell is its rectangle mapped onto a plane, a cylinder or a sphere, meshed as galerkin's structured shell mesh. Without `layers` it is solved as the isotropic shell; with `layers` and a `material_axis` as the laminated shell.
  - Plies name `materials` records, isotropic or `orthotropic` ([E1, E2], ν12, [G12, G13, G23], [α1, α2]).
  - Loads are uniform pressure, traction (shells) and temperatures (laminates), and point forces at grid vertices. Plates take clamped or simply supported sides; shells hold global components per side.
  - Every example equals the engine called directly, bit for bit.
  - The Scordelis–Lo roof as a document is within 3.3e-3 of its published 0.3024. A clamped [45/−45] plate is within 1.1e-3 (deflection) and 7.6e-4 (in-plane displacement) of an independent scikit-fem model's stored values.

  [Plates and shells](docs/packages/simcase/mechanics_shell.md).

## 한국어

- `simcase`: **`mechanics.plate2d`와 `mechanics.shell3d`, 직사각형 문서의 정적인 판과 쉘.**
  - 판은 그 직사각형입니다. `layers`가 없으면 galerkin의 등방 Reissner–Mindlin 판으로, 있으면 적층판으로 풉니다.
  - 쉘은 그 직사각형을 평면·원통·구면에 옮긴 것이며, galerkin의 구조 쉘 메시로 메시합니다. `layers`가 없으면 등방 쉘로, `layers`와 `material_axis`가 있으면 적층 쉘로 풉니다.
  - 층은 등방 또는 `orthotropic`([E1, E2], ν12, [G12, G13, G23], [α1, α2]) `materials` 기록을 가리킵니다.
  - 하중은 균일 압력, 표면력(쉘), 온도(적층)와 격자 꼭짓점의 점하중입니다. 판은 고정·단순 지지 변을 받고, 쉘은 변마다 전역 성분을 고정합니다.
  - 모든 예제가 엔진을 직접 부른 결과와 비트까지 같습니다.
  - 문서로 푼 Scordelis–Lo 지붕은 발표값 0.3024에서 3.3e-3 안입니다. 고정된 [45/−45] 판은 독립 scikit-fem 모델의 저장값에서 처짐 1.1e-3, 면내 변위 7.6e-4 안입니다.

  [판과 쉘](packages/simcase/mechanics_shell.md).
