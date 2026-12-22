# Added

## English

- `simcase` Studio: **Darcy flow on the 2D physics page.** `flow.darcy2d` documents open, are edited and run on the 2D physics page (the seepage under a sheet pile ships as an example; **Problem types → Darcy flow (steady)** opens it). The tree edits the medium's isotropic permeability and viscosity (a region document's materials or a rectangle's entry), each boundary's pore pressure, inward volumetric flux or impermeable wall, each region's fluid source, the element order and the element size or subdivision count; a tensor permeability, a time table and gravity are shown and kept as written. The page draws the pore pressure and the Darcy flux, its arrows and streamlines (the record's vector may now be given per triangle), gives each named boundary's outward flow rate and the flow balance (less the fluid source when there is one) with the engine's balance residual; every number is `simcase.run`'s. Meshes over 100,000 triangles are refused before solving. The kind is no longer refused as headless. [Workspace: porous media on the 2D page](docs/packages/simcase/workspace.md#porous-media-on-the-2d-page).

## 한국어

- `simcase` Studio: **2D 물리 화면의 다르시 유동.** `flow.darcy2d` 문서를 2D 물리 화면에서 열고 고치고 실행합니다(널말뚝 아래 침투를 예제로 배포; **Problem types → Darcy flow (steady)**로 엽니다). 트리에서 매질의 등방 투과도와 점성 계수(영역 문서의 재료 또는 직사각형의 항목), 경계마다 간극 수압·들어오는 체적 유속·불투수 벽, 영역마다 유체 원천, 요소 차수, 요소 크기 또는 분할 수를 고칩니다. 텐서 투과도, 시간 표, 중력은 적힌 그대로 보이고 남습니다. 화면은 간극 수압과 다르시 유속, 그 화살표와 유선(기록의 벡터를 이제 삼각형마다 줄 수 있음)을 그리고, 이름이 있는 경계마다 바깥 방향 유량과 유량 수지(유체 원천이 있으면 그것을 뺌), 엔진의 수지 잔차를 보입니다. 모든 수는 `simcase.run`의 것입니다. 삼각형 100,000개를 넘는 메시는 풀기 전에 거부합니다. 이 종류는 더 이상 헤드리스로 거부되지 않습니다. [작업 공간: 2D 화면의 다공성 매질](packages/simcase/workspace.md#2d-화면의-다공성-매질).
