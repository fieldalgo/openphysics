# Changed

## English

- `galerkin`, `simcase`: **the warning for gas entering through a subsonic outflow now says why it matters and what to do.** Such an outflow fixes only the pressure, so the temperature and speed of the gas that enters are not determined and the answer depends on them: lower the outflow pressure (below the normal-shock pressure of a supersonic flow that reaches it), move the outflow further away, or make that boundary an inflow. The warning is still given for any entering gas: no share of it was found that separates a correct answer (a Mach 2 duct at 8 times its inflow pressure gives the exact shock and lets in 0.0183 of its outflow while the shock settles) from one that depends on the entering gas (a vortex reaching the outflow behind a step, 0.0038); this is registered, not met. [Compressible flow](docs/packages/galerkin/compressible_flow.md).

## 한국어

- `galerkin`, `simcase`: **아음속 유출로 기체가 들어올 때의 경고가 이제 왜 중요한지와 무엇을 할지 말합니다.** 그런 유출은 압력만 정하므로 들어오는 기체의 온도와 속도가 정해지지 않고 답이 그에 달립니다. 유출 압력을 낮추거나(닿는 초음속 흐름의 수직 충격파 압력 아래로), 유출을 더 멀리 옮기거나, 그 경계를 유입으로 만드십시오. 경고는 여전히 들어오는 기체가 있으면 냅니다. 맞는 답(유입 압력의 8배로 붙든 마하 2 관은 정확한 충격파를 내고, 충격파가 자리 잡는 동안 유출의 0.0183을 들임)과 들어오는 기체에 달린 답(계단 뒤 소용돌이가 유출에 닿음, 0.0038)을 가르는 몫을 찾지 못했고, 등록, 미충족으로 적었습니다. [압축성 유동](packages/galerkin/compressible_flow.md).
