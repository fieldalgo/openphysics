# Added

## English

- `simcase` Studio: **Biot consolidation on the 2D physics page.** `mechanics.poroelasticity2d` documents open, are edited and run on the 2D physics page (Terzaghi's column ships as an example; **Problem types → Poroelastic consolidation (Biot)** opens it). The tree adds the skeleton (Young's modulus, Poisson's ratio, the Biot coefficient) and each boundary's support, traction or none. A time slider shows at each instant the pore pressure, the displacement, the volumetric strain, the fluid content, the effective stress and the Darcy flux, and each boundary's flow rate, reaction force, applied force and mean displacement; **Over time** draws the largest displacement. Every number is `simcase.run`'s; a run whose record would exceed 8 MB is refused before solving. The kind is no longer refused as headless. [Workspace: porous media on the 2D page](docs/packages/simcase/workspace.md#porous-media-on-the-2d-page).

## 한국어

- `simcase` Studio: **2D 물리 화면의 Biot 압밀.** `mechanics.poroelasticity2d` 문서를 2D 물리 화면에서 열고 고치고 실행합니다(Terzaghi 기둥을 예제로 배포; **Problem types → Poroelastic consolidation (Biot)**로 엽니다). 트리에 골격(영률, 푸아송 비, Biot 계수)과 경계마다 지지·견인력·없음이 더해집니다. 시간 슬라이더는 순간마다 간극 수압, 변위, 체적 변형률, 유체 함량, 유효 응력, 다르시 유속과, 경계마다 유량·반력·가한 힘·평균 변위를 보이고, **Over time**은 가장 큰 변위를 그립니다. 모든 수는 `simcase.run`의 것이며, 기록이 8 MB를 넘을 실행은 풀기 전에 거부합니다. 이 종류는 더 이상 헤드리스로 거부되지 않습니다. [작업 공간: 2D 화면의 다공성 매질](packages/simcase/workspace.md#2d-화면의-다공성-매질).
