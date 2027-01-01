# Changed

## English

- The energy check of the transient FSI engines (W-FSI-ENERGY) documents a limit: a run driven by an inflow from rest can warn in the first steps of the inflow's rise although it is accurate, because the reference there, the loads' work so far, is still near zero. On a heavy plate at Δt 0.000625 and 0.0003125 the run warns at step 5 and stays within 1 % of the converged deflection, the excess later in the run 0.001–0.002. The warning names the step it fired at; a warning in the rise with a small excess later came from the start. The rule and its constants are unchanged. [Transient 2D FSI](docs/packages/galerkin/fsi.md#the-energy-check).

## 한국어

- 과도 FSI 엔진의 에너지 검사(W-FSI-ENERGY)에 한계를 적었습니다. 정지에서 유입으로 모는 실행은 정확해도 유입이 오르는 첫 단계들에서 경고할 수 있습니다. 그때의 기준인 지금까지 하중의 일이 아직 0에 가깝기 때문입니다. 무거운 판에서 Δt 0.000625와 0.0003125는 5단계째에 경고하지만 수렴한 처짐과 1 % 안이고, 실행 뒤쪽의 초과량은 0.001–0.002입니다. 경고는 울린 단계를 밝히며, 오름 안의 경고에 뒤쪽 초과량이 작으면 시작에서 온 것입니다. 규칙과 상수는 그대로입니다. [에너지 검사](packages/galerkin/fsi.md#에너지-검사).
