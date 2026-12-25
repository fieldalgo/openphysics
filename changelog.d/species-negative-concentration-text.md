# Changed

## English

- `galerkin`, `simcase`: **`W-NEGATIVE-CONCENTRATION` says where a 2D species falls below zero and why it likely does.** The message names the output time, the node and the cell Peclet number there. Above 1 it calls a front the mesh does not resolve the likely cause and says that smaller time steps do not remove it; below 1, in time, it names a diffusion layer √(D t) thinner than two cells; with a nonlinear rate it adds the second root. The shipped Stokes channel from empty at 1 mm: −0.308 mol/m³ at 1 s near the inlet at a cell Peclet number of 17, −0.025 at 0.125 mm (162 steps, 22 minutes); the steps do not change it. Nothing computed changes. [2D species transport documents](docs/packages/simcase/species_transport2d.md).

## 한국어

- `galerkin`, `simcase`: **`W-NEGATIVE-CONCENTRATION`이 2D 화학종이 어디서 0 아래로 내려가는지, 그리고 그럴 가능성이 큰 까닭을 알립니다.** 메시지가 출력 시각, 절점, 거기의 셀 페클레 수를 적습니다. 1보다 크면 메시가 풀지 못하는 앞면을 가능성이 큰 원인으로 대고 시간 단계를 줄여도 없어지지 않는다고 적으며, 1보다 작으면 시간 실행에서 셀 두 개보다 얇은 확산층 √(D t)를 댑니다. 비선형 속도이면 두 번째 근을 덧붙입니다. 함께 배포하는 Stokes 채널을 빈 상태에서 1 mm로 풀면 1 s에 입구 가까이에서 셀 페클레 수 17로 −0.308 mol/m³, 0.125 mm에서는 −0.025(162단계, 22분)이고, 단계는 이를 바꾸지 않습니다. 계산하는 것은 바뀌지 않습니다. [2D 화학종 이동 문서](packages/simcase/species_transport2d.md).
