# Fixed

## English

- `galerkin`: **a compressible run whose flow broke up on the way and in which gas flows in through a `SubsonicOutflow` at the end is refused instead of returned.** Such an outflow fixes only the pressure, so the gas that enters is not determined: a Mach 2 duct held at 20 times its inflow pressure (the gas behind the shock moves inward at 1.26 times the inflow's sound speed) was returned with answers that changed with the time step, and refused at one step. It now raises `CompressibleFlowCollapseError`, naming the time the flow broke up, the rule and the inflow through the outflow. A run that broke up and has no net inflow at the end returns with a `RuntimeWarning` naming the time and the rule. New tests hold the exact shocks below the outflow limit (back pressures 6 and 8: the shock within 0.15 cells, the state behind within 0.55 %). [Compressible flow](docs/packages/galerkin/compressible_flow.md).

## 한국어

- `galerkin`: **도중에 무너졌고 끝에 `SubsonicOutflow`로 기체가 들어오는 압축성 실행을 돌려주지 않고 거절합니다.** 그런 유출은 압력만 정하므로 들어오는 기체가 정해지지 않습니다. 유입 압력의 20배로 붙든 마하 2 관(충격 뒤 기체가 유입 음속의 1.26배로 안으로 움직임)은 시간 걸음에 따라 바뀌는 답으로 돌려졌고 한 걸음에서는 거절되었습니다. 이제 `CompressibleFlowCollapseError`를 내며, 무너진 시각, 규칙, 유출로 들어오는 양을 적습니다. 무너졌지만 끝에 순 유입이 없는 실행은 시각과 규칙을 적은 `RuntimeWarning`과 함께 돌려줍니다. 새 시험이 유출 한계 아래의 정확한 충격파를 봅니다(배압 6과 8: 충격 위치 0.15칸 안, 뒤 상태 0.55 % 안). [압축성 유동](packages/galerkin/compressible_flow.md).
