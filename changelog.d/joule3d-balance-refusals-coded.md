# Fixed

## English

- `simcase`: `joule.steady3d` and `joule.transient3d` refuse every galerkin balance-check failure by name (`E-CONTRACT`), at any conductivity ratio. Below the ratio limit, a power-balance failure (a poor conductor next to the reference terminal, such as the two-layer rod at 1e-4 S/m against 10 S/m) used to reach the caller as a bare `ValueError`. It is now refused at the lowest-conductivity material: "The electric solve did not pass its power balance check at a conductivity ratio of about 1e5 (…): a poor conductor next to the reference terminal can cause this below 1e6. Give the insulator a larger conductivity or treat it as void." A heat-balance failure is refused at the physics entry, with words asking for a report. galerkin's message stays chained as the cause. [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#validation).

## 한국어

- `simcase`: `joule.steady3d`와 `joule.transient3d`가 전도도 비와 상관없이 galerkin 수지 검사 실패를 모두 이름을 밝혀 거부합니다(`E-CONTRACT`). 비 한계 아래의 전력 수지 실패(10 S/m 옆 1e-4 S/m의 두 층 막대처럼 나쁜 도체가 기준 단자 옆에 있을 때)는 지금까지 맨 `ValueError`로 호출자에게 갔습니다. 이제 전도도가 가장 낮은 재료에서 거부합니다: "The electric solve did not pass its power balance check at a conductivity ratio of about 1e5 (…): a poor conductor next to the reference terminal can cause this below 1e6. Give the insulator a larger conductivity or treat it as void." 열 수지 실패는 물리 항목에서 거부하고, 문구는 보고를 요청합니다. galerkin의 메시지는 원인으로 이어 붙습니다. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#검증).
