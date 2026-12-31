# Fixed

## English

- `simcase`: **a transient conjugate heat document's energy balance counts the heat that leaves with the flow.** The kind took `∫ρc u·∇T` for it, which differs from the net enthalpy through the exterior by the discrete flow's velocity divergence, and reported a closure of 5e-12 where `thermal.conjugate2d` warned `W-ENERGY-BALANCE`. The summary's `energy` now gives `exterior_enthalpy_outflow_heat` and `relative_energy_balance`, judged over the whole run and at every step above a floor of 1e-6 of the run's largest rate and 1e-10 of the step's gross scale, and the kind warns as the steady kind does: settled, the two agree to 4e-11. Registered, not met: the first form of the plug-flow check, 7.4e-8 for 1e-9 at a step where only rounding is left. `galerkin`: `balance_gross_scale_per_depth`, that gross scale per step. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **과도 공액 열전달 문서의 에너지 수지가 유동과 함께 나가는 열을 셉니다.** 이 종류는 `∫ρc u·∇T`를 그 열로 보았는데, 이는 바깥으로 나가는 순 엔탈피와 이산 유동의 속도 발산만큼 다르며, `thermal.conjugate2d`가 `W-ENERGY-BALANCE`를 내는 곳에서 닫힘 5e-12를 보고했습니다. 이제 요약의 `energy`가 `exterior_enthalpy_outflow_heat`와 `relative_energy_balance`를 주고, 실행 전체와 실행의 가장 큰 열률의 1e-6·단계 총 척도의 1e-10 하한을 넘는 모든 단계에서 판정하며, 정상 종류처럼 경고합니다. 정상 상태에서 둘은 4e-11까지 같습니다. 등록, 미충족: 플러그 유동 검사의 처음 형태, 반올림만 남은 단계에서 1e-9 기준에 7.4e-8. `galerkin`: 단계마다의 그 총 척도 `balance_gross_scale_per_depth`. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
