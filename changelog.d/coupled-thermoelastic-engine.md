# Added

## English

- `simcase`: **the coupled thermo-elastic loop on tetrahedra.** `solve_transient_thermoelastic3d_coupled` runs one staggered Picard loop per backward Euler interval. It takes the heat step with the thermoelastic heat −T₀ β (tr ε_k − tr ε_(n−1)) / Δt and the capacity at constant strain ρc − 3 T₀ α β, then the elastic solve at the relaxed temperature, and optionally the electric solve first. It stops on the temperature, the displacement and the conductivity tolerances. A capacity that is not positive raises `CapacityError`, and a loop that does not converge raises `CouplingError` with its interval.

## 한국어

- `simcase`: **사면체 위의 연성 열탄성 반복.** `solve_transient_thermoelastic3d_coupled`는 후진 오일러 구간마다 엇갈린 Picard 반복을 한 번 돕니다. 열탄성 열 −T₀ β (tr ε_k − tr ε_(n−1)) / Δt와 일정 변형률 열용량 ρc − 3 T₀ α β로 열 단계를 풀고, 이완된 온도에서 탄성 문제를 풀며, 필요하면 그 전에 전기 문제를 풉니다. 온도·변위·전도도 허용치를 만족하면 멈춥니다. 열용량이 양이 아니면 `CapacityError`를, 수렴하지 않으면 그 구간과 함께 `CouplingError`를 냅니다.
